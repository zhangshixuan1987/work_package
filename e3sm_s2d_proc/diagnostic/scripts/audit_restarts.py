#!/usr/bin/env python
"""Step 2 of docs/framework.md §12: are the FOSIR and Reanalysis initial states identical except the ocean?

    python audit_restarts.py --ic-root ICS --output-dir OUT [--task I --ntasks N] [--dates D ...] [--workers 16]
    python audit_restarts.py --ic-root ICS --output-dir OUT --combine

ICS: initialization root (<ic_set>/<YYYY-MM-DD>-00000/, experiments.yaml ic_layout). Every date folder present
in both IC sets is checked; --task/--ntasks takes every N-th date (a job array), --dates a subset.

For each date (configs/inventory.yaml `restarts`):
- shared components (sea ice, land, river, coupler) and the 10 atmosphere members: every numeric variable is
  read from both sets and compared exactly (NaN equal to NaN). Headers are not compared (the files were
  rewritten by ncks --hdr_pad, so bytes differ).
- rpointer files: text compared.
- ocean restart: which variables differ, the RMS FOSIR - Reanalysis difference of the top-level temperature
  over all cells, and the EqPac_h 0-300 m mean temperature of each set (util.enso_study.ic_ocean_states).
- atmospheric perturbations (Reanalysis set): which variables of EN01-EN09 differ from EN00, and the RMS and
  maximum |difference| of T.

Outputs: parts/<date>_{files,perturbations}.csv per date; --combine writes restart_files.csv,
restart_perturbations.csv and restart_report.md.
"""
from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # diagnostic/
from util import enso_study as es  # noqa: E402

CHUNK_BYTES = 512 * 2**20


def _equal(a, b):
    a, b = np.ma.filled(a, np.nan) if np.ma.isMaskedArray(a) else a, np.ma.filled(b, np.nan) if np.ma.isMaskedArray(b) else b
    if a.dtype.kind == "f" or b.dtype.kind == "f":
        both_nan = np.isnan(a) & np.isnan(b)
        d = np.where(both_nan, 0.0, np.abs(a.astype(np.float64) - b.astype(np.float64)))
        d = np.where(np.isnan(d), np.inf, d)
        return float(d.max()) if d.size else 0.0
    return 0.0 if np.array_equal(a, b) else float(np.abs(a.astype(np.float64) - b.astype(np.float64)).max())


def compare_files(task):
    """Exact comparison of every numeric variable of two netCDF files, read in slices of the first dimension."""
    import netCDF4

    date, component, fa, fb = task
    row = {"date": date, "component": component, "file": Path(fa).name}
    if not (Path(fa).is_file() and Path(fb).is_file()):
        row.update(status="missing", missing_a=not Path(fa).is_file(), missing_b=not Path(fb).is_file())
        return row
    t0 = time.time()
    with netCDF4.Dataset(fa) as A, netCDF4.Dataset(fb) as B:
        va, vb = set(A.variables), set(B.variables)
        only = sorted(va ^ vb)
        ndiff, nnum, maxd, diffs = 0, 0, 0.0, []
        for v in sorted(va & vb):
            x, y = A[v], B[v]
            if x.dtype.kind not in "fiu" or y.dtype.kind not in "fiu":
                continue
            nnum += 1
            if x.shape != y.shape:
                ndiff += 1
                diffs.append(f"{v}(shape)")
                continue
            if x.ndim == 0:
                d = _equal(np.asarray(x[...]), np.asarray(y[...]))
            else:
                step = max(1, int(CHUNK_BYTES // max(1, x.dtype.itemsize * int(np.prod(x.shape[1:])))))
                d = 0.0
                for i in range(0, x.shape[0], step):
                    d = max(d, _equal(x[i:i + step], y[i:i + step]))
            if d > 0:
                ndiff += 1
                diffs.append(v)
                maxd = max(maxd, d)
    row.update(status="identical" if ndiff == 0 and not only else "differ", n_numeric=nnum, n_differ=ndiff,
               differ_vars=";".join(diffs[:20]), only_in_one=";".join(only[:20]), max_abs_diff=maxd,
               seconds=round(time.time() - t0, 1))
    return row


def compare_text(date, name, fa, fb):
    a = Path(fa).read_text().strip() if Path(fa).is_file() else None
    b = Path(fb).read_text().strip() if Path(fb).is_file() else None
    return {"date": date, "component": "rpointer", "file": name,
            "status": "missing" if a is None or b is None else ("identical" if a == b else "differ")}


def ocean_task(task):
    """Ocean restart: variables that differ, top-level temperature RMS difference, EqPac_h 0-300 m means."""
    import netCDF4

    date, fa, fb, box, depths = task
    row = compare_files((date, "ocean", fa, fb))
    if row.get("status") == "missing":
        return row
    with netCDF4.Dataset(fa) as A, netCDF4.Dataset(fb) as B:
        ta, tb = A["temperature"][0, :, 0], B["temperature"][0, :, 0]
        w = A["areaCell"][:]
    d = np.asarray(tb - ta)
    row["sst_rms_fosir_minus_reanalysis"] = float(np.sqrt(np.sum(w * d**2) / np.sum(w)))
    for name, f in (("reanalysis", fa), ("fosir", fb)):
        out, _ = es.ic_ocean_states(f, {box[0]: box[1]}, depths)
        for k, v in out[box[0]].items():
            if k.startswith("tmean"):
                row[f"{box[0]}_{k}_{name}"] = v
    return row


def perturbation_task(task):
    """Atmosphere member k vs EN00 within one IC set."""
    import netCDF4

    date, member, f0, fk = task
    row = compare_files((date, f"atm EN{member:02d} vs EN00", f0, fk))
    row["member"] = f"EN{member:02d}"
    if row.get("status") == "missing":
        return row
    with netCDF4.Dataset(f0) as A, netCDF4.Dataset(fk) as B:
        d = np.asarray(B["T"][:], dtype=np.float64) - np.asarray(A["T"][:], dtype=np.float64)
    row["T_rms"] = float(np.sqrt(np.mean(d**2)))
    row["T_maxabs"] = float(np.abs(d).max())
    return row


def run_date(date, ic_root, exp, inv, workers):
    ra, fo = exp["strategies"]["Reanalysis"]["ic_set"], exp["strategies"]["FOSIR"]["ic_set"]
    da, db = Path(ic_root) / ra / f"{date}-00000", Path(ic_root) / fo / f"{date}-00000"
    r = inv["restarts"]
    tasks = [(date, comp, str(da / pat.format(date=date)), str(db / pat.format(date=date)))
             for comp, pat in r["shared"].items()]
    tasks += [(date, f"atm EN{k:02d}", str(da / r["atmosphere"].format(member=k, date=date)),
               str(db / r["atmosphere"].format(member=k, date=date))) for k in range(10)]
    regions = es.load_config("regions")
    boxes = regions.get("boxes", regions)
    box = (inv["ocean_diag_box"], boxes[inv["ocean_diag_box"]])
    ocean = (date, str(da / r["ocean"].format(date=date)), str(db / r["ocean"].format(date=date)), box,
             inv["ocean_diag_depths"][1:])
    pert = [(date, k, str(da / r["atmosphere"].format(member=0, date=date)),
             str(da / r["atmosphere"].format(member=k, date=date))) for k in range(1, 10)]
    with ProcessPoolExecutor(workers) as pool:
        fut_o = pool.submit(ocean_task, ocean)
        rows = list(pool.map(compare_files, tasks))
        prow = list(pool.map(perturbation_task, pert))
        rows.append(fut_o.result())
    rows += [compare_text(date, n, da / n, db / n) for n in r["rpointers"]]
    return pd.DataFrame(rows), pd.DataFrame(prow)


def combine(out):
    parts = out / "parts"
    files = pd.concat([pd.read_csv(f) for f in sorted(parts.glob("*_files.csv"))], ignore_index=True)
    pert = pd.concat([pd.read_csv(f) for f in sorted(parts.glob("*_perturbations.csv"))], ignore_index=True)
    files.to_csv(out / "restart_files.csv", index=False)
    pert.to_csv(out / "restart_perturbations.csv", index=False)
    comp = files.assign(kind=files.component.str.replace(r" EN\d\d", "", regex=True))
    tab = comp.groupby(["kind", "status"]).size().unstack(fill_value=0)
    nd = files.date.nunique()
    lines = [f"# Restart comparison: Reanalysis (BruteForce) vs FOSIR (JRA55-FOSIRL) ({time.strftime('%Y-%m-%d')})", "",
             f"{nd} dates ({files.date.min()} to {files.date.max()}). Every numeric variable compared exactly; headers "
             "not compared.", "", es.md(tab), ""]
    non_ocean = comp[(comp.kind != "ocean") & (comp.status != "identical")]
    lines += [f"Non-ocean files that are not identical: {len(non_ocean)}.", ""]
    if len(non_ocean):
        lines += [es.md(non_ocean[["date", "component", "status", "differ_vars", "only_in_one"]].head(40)), ""]
    oc = files[files.component == "ocean"]
    if "sst_rms_fosir_minus_reanalysis" in oc:
        lines += ["Ocean restart, FOSIR - Reanalysis: top-level temperature RMS difference (area-weighted, all cells): "
                  f"median {oc.sst_rms_fosir_minus_reanalysis.median():.2f} °C, range "
                  f"{oc.sst_rms_fosir_minus_reanalysis.min():.2f}-{oc.sst_rms_fosir_minus_reanalysis.max():.2f} °C.", ""]
    if len(pert):
        lines += ["Atmospheric perturbations (Reanalysis set, member vs EN00): variables that differ, and T:", "",
                  es.md(pert.groupby("differ_vars").size().rename("member-dates")), "",
                  f"T RMS: median {pert.T_rms.median():.3g} K (range {pert.T_rms.min():.3g}-{pert.T_rms.max():.3g}); "
                  f"max |dT| up to {pert.T_maxabs.max():.3g} K.", ""]
    (out / "restart_report.md").write_text("\n".join(lines) + "\n")
    print((out / "restart_report.md").read_text())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ic-root", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--task", type=int, default=0)
    p.add_argument("--ntasks", type=int, default=1)
    p.add_argument("--dates", nargs="*")
    p.add_argument("--workers", type=int, default=16)
    p.add_argument("--combine", action="store_true")
    args = p.parse_args()
    out = Path(args.output_dir)
    (out / "parts").mkdir(parents=True, exist_ok=True)
    if args.combine:
        combine(out)
        return
    exp, inv = es.load_config("experiments"), es.load_config("inventory")
    ra, fo = exp["strategies"]["Reanalysis"]["ic_set"], exp["strategies"]["FOSIR"]["ic_set"]
    both = sorted({d.name[:10] for d in (Path(args.ic_root) / ra).glob("????-??-??-00000")} &
                  {d.name[:10] for d in (Path(args.ic_root) / fo).glob("????-??-??-00000")})
    dates = args.dates or both[args.task::args.ntasks]
    for date in dates:
        if (out / "parts" / f"{date}_files.csv").is_file():
            print(date, "done before; skipped", flush=True)
            continue
        t0 = time.time()
        f, pr = run_date(date, args.ic_root, exp, inv, args.workers)
        pr.to_csv(out / "parts" / f"{date}_perturbations.csv", index=False)
        f.to_csv(out / "parts" / f"{date}_files.csv", index=False)  # written last: marks the date complete
        print(date, dict(f.status.value_counts()), f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
