#!/usr/bin/env python
"""Step 1 of docs/framework.md §12: inventory, timestamps, coverage and provenance of every forecast.

    python audit_inventory.py --hindcast-root POST --raw-root Reanalysis=RAW_BF --raw-root FOSIR=RAW_FOSIRL \
        --case-root CASES --realtime-root RT_POST --output-dir OUT [--workers 32]

POST: hindcast post-processing root (experiments.yaml hindcast_layout). RAW_*: raw archive roots of each
strategy (native MPAS-O history, raw_ocean_history_layout). CASES: CIME case directories (case_layout).
RT_POST: RTENSO2026 post-processing root (experiments.yaml realtime.layout).

Header reads only; no data are changed. For every system x start x member x field (configs/inventory.yaml):
the file, its record count, the months of its records (EAM: lower time_bnds; MPAS-O: xtime_startMonthly),
whether they run from the start month for the expected length, units, shape and calendar. Also the count of
native monthly ocean history files per member, and, from the case directories, code version, source tree,
compset, reference case/date, atmosphere and land IC files and the GHG forcing file.

Namelists: every key of the resolved CaseDocs namelists and the SourceMods files is compared across the surviving
case directories after normalizing case name, start date and member; keys with more than one value are listed.

Outputs: hindcast_files.csv, realtime_files.csv, ocean_history.csv, case_provenance.csv, namelist_varying.csv,
start_summary.csv, inventory_report.md.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # diagnostic/
from util import enso_study as es  # noqa: E402

NMEM = 10


def starts(exp):
    """(strategy, init_year, init_month, nlead) of every hindcast start, May/Nov and the Feb/Aug extras."""
    out = []
    for s, cfg in exp["strategies"].items():
        for m in cfg["init_months"]:
            out += [(s, y, m, cfg["nlead"]) for y in range(cfg["years"][0], cfg["years"][1] + 1)]
    for s, cfg in exp.get("extra_starts", {}).items():
        for m in cfg["init_months"]:
            out += [(s, y, m, exp["strategies"][s]["nlead"]) for y in cfg["years"]]
    return out


def file_months(path):
    """(months, n records, units, shape, calendar) of a time-series file, from its header and time metadata."""
    import cftime
    import netCDF4

    with netCDF4.Dataset(path) as ds:
        var = [v for v in ds.variables if ds[v].dimensions[:1] == ("time",) and ds[v].ndim >= 2
               and not v.startswith("xtime") and not v.endswith("bnds")]
        v = ds[var[0]] if var else None
        if "xtime_startMonthly" in ds.variables:
            raw = ds["xtime_startMonthly"][:]
            months = []
            for rec in raw:
                s = b"".join(x for x in np.ma.filled(rec, b"") if x).decode().strip()
                months.append((int(s[0:4]), int(s[5:7])))
        else:
            t = ds["time"]
            b = ds[t.getncattr("bounds")][:, 0]
            dates = cftime.num2date(b, t.getncattr("units"), calendar=t.getncattr("calendar"))
            months = [(d.year, d.month) for d in dates]
        cal = ds["time"].getncattr("calendar") if "calendar" in ds["time"].ncattrs() else ""
        units = v.getncattr("units") if v is not None and "units" in v.ncattrs() else ""
        shape = "x".join(str(n) for n in v.shape) if v is not None else ""
    return months, len(months), units, shape, cal


def check_file(task):
    kind, system, case, year, month, member, field, info, pattern, nlead = task
    row = {"kind": kind, "system": system, "init_year": year, "init_month": month, "member": f"EN{member:02d}",
           "field": field, "file_var": info["var"], "nlead_expected": nlead}
    matches = sorted(glob.glob(pattern))
    row["nfiles"] = len(matches)
    if len(matches) != 1:
        row["status"] = "missing" if not matches else "ambiguous"
        row["path"] = pattern
        return row
    path = matches[0]
    row["path"] = path
    try:
        months, n, units, shape, cal = file_months(path)
    except Exception as err:  # unreadable header: record, do not stop
        row.update(status="unreadable", error=str(err)[:200])
        return row
    problems = es.check_consecutive(months, year, month, nlead)
    row.update(nrec=n, first="%04d-%02d" % months[0], last="%04d-%02d" % months[-1], units=units, shape=shape,
               calendar=cal, month_problems="; ".join(problems),
               status="ok" if not problems and n == nlead else ("short" if n < nlead else ("long" if not problems else "months")))
    return row


def ocean_history(task):
    system, case, year, month, member, pattern, nlead = task
    files = sorted(glob.glob(pattern))
    stamps = [re.search(r"\.(\d{4})-(\d{2})-01\.nc$", f) for f in files]
    months = [(int(m.group(1)), int(m.group(2))) for m in stamps if m]
    problems = es.check_consecutive(months, year, month, nlead)
    return {"system": system, "init_year": year, "init_month": month, "member": f"EN{member:02d}",
            "nfiles": len(files), "first": "%04d-%02d" % months[0] if months else "",
            "last": "%04d-%02d" % months[-1] if months else "", "month_problems": "; ".join(problems),
            "status": "ok" if files and not problems else ("missing" if not files else "incomplete"),
            "bytes_first": Path(files[0]).stat().st_size if files else 0}


def _xml_value(text, key):
    m = re.search(rf'id="{key}"[^>]*value="([^"]*)"', text)
    return m.group(1) if m else ""


def _nml_value(path, key):
    if not path.is_file():
        return ""
    m = re.search(rf"^\s*{key}\s*=\s*'?([^'\n,]*)'?", path.read_text(errors="replace"), re.M)
    return m.group(1).strip() if m else ""


NAMELISTS = ("atm_in", "lnd_in", "mpaso_in", "mpassi_in", "mosart_in", "drv_in", "drv_flds_in")


def parse_namelist(path):
    """{group/key: value} of a resolved Fortran namelist (CaseDocs); continuation lines joined."""
    out, group, key = {}, "", None
    for line in path.read_text(errors="replace").splitlines():
        s = line.split("!")[0].rstrip() if "'" not in line.split("!")[0] else line.rstrip()
        if not s.strip():
            continue
        t = s.strip()
        if t.startswith("&"):
            group, key = t[1:].strip(), None
            continue
        if t == "/":
            key = None
            continue
        m = re.match(r"([A-Za-z0-9_%()]+)\s*=\s*(.*)$", t)
        if m:
            key = f"{group}/{m.group(1).lower()}"
            out[key] = m.group(2).strip()
        elif key:
            out[key] += " " + t
    return out


def normalize(value, case, year, month, member):
    """Remove what legitimately varies between cases: case name, start date, member."""
    v = value.replace(case, "CASE")
    for pat in (f"{year}-{month:02d}-01", f"{year}{month:02d}01", f"{year}-{month:02d}"):
        v = v.replace(pat, "DATE")
    return re.sub(r"EN\d\d", "ENxx", v)


def case_provenance(task):
    kind, system, case, year, month, member, case_dir = task
    d = Path(case_dir)
    row = {"kind": kind, "system": system, "init_year": year, "init_month": month, "member": f"EN{member:02d}",
           "case_dir": case_dir, "exists": d.is_dir()}
    if not d.is_dir():
        return row
    text = ""
    for f in ("env_case.xml", "env_run.xml", "env_build.xml"):
        p = d / f
        text += p.read_text(errors="replace") if p.is_file() else ""
    for key in ("MODEL_VERSION", "SRCROOT", "COMPSET", "RUN_TYPE", "RUN_REFCASE", "RUN_REFDATE", "RUN_STARTDATE",
                "RUN_REFDIR"):
        row[key.lower()] = _xml_value(text, key)
    docs = d / "CaseDocs"
    row["atm_in"] = (docs / "atm_in").is_file()
    ghg = _nml_value(docs / "atm_in", "bndtvghg")
    row["bndtvghg"] = Path(ghg).name if ghg else ""
    row["forcing"] = ("ssp245" if re.search(r"ssp|SSP", ghg) else "historical" if "0000-2014" in ghg else
                      ("unknown" if ghg else ""))
    row["ncdata"] = Path(_nml_value(docs / "atm_in", "ncdata")).name
    row["finidat"] = Path(_nml_value(docs / "lnd_in", "finidat")).name
    row["ncdata_member_ok"] = f"EN{member:02d}" in row["ncdata"] if row["ncdata"] else None
    row["ncdata_date_ok"] = f"{year}-{month:02d}-01" in row["ncdata"] if row["ncdata"] else None
    mods = sorted(str(f.relative_to(d / "SourceMods")) for f in (d / "SourceMods").glob("src.*/*") if f.name != "README")
    row["sourcemods"] = ";".join(mods)
    nml = {}
    for name in NAMELISTS:
        if (docs / name).is_file():
            for k, v in parse_namelist(docs / name).items():
                nml[f"{name}:{k}"] = normalize(v, case, year, month, member)
    for f in mods:
        txt = (d / "SourceMods" / f).read_text(errors="replace")
        nml[f"SourceMods:{f}"] = hashlib.md5(normalize(txt, case, year, month, member).encode()).hexdigest()
    row["_nml"] = nml
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hindcast-root", required=True)
    p.add_argument("--raw-root", action="append", required=True, help="STRATEGY=PATH, one per strategy")
    p.add_argument("--case-root", required=True)
    p.add_argument("--realtime-root", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--workers", type=int, default=32)
    args = p.parse_args()
    raw_roots = dict(r.split("=", 1) for r in args.raw_root)
    exp, inv = es.load_config("experiments"), es.load_config("inventory")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    hc = starts(exp)
    file_tasks, hist_tasks, case_tasks = [], [], []
    for s, y, m, nlead in hc:
        case = es.case_prefix(exp, s)
        for k in range(NMEM):
            for f, info in inv["fields"].items():
                pat = str(Path(args.hindcast_root) / exp["hindcast_layout"].format(
                    case=case, yyyymm=f"{y}{m:02d}", member=k, realm=info["realm"], var=info["var"]))
                file_tasks.append(("hindcast", s, case, y, m, k, f, info, pat, nlead))
            hist_tasks.append((s, case, y, m, k, str(Path(raw_roots[s]) / exp["raw_ocean_history_layout"].format(
                case=case, yyyymm=f"{y}{m:02d}", member=k)), nlead))
            case_tasks.append(("hindcast", s, case, y, m, k, str(Path(args.case_root) / exp["case_layout"].format(
                case=case, yyyymm=f"{y}{m:02d}", member=k))))
    rt = exp["realtime"]
    rt_tasks = []
    for conf, tag in rt["configurations"].items():
        case = f"{exp['model_prefix']}_{tag}"
        for y in rt["years"]:
            for m in rt["init_months"]:
                nlead = rt["nlead_extended"].get(f"{y}-{m:02d}", rt["nlead"])
                length = f"{nlead // 12}yr"
                for k in range(rt["members"]):
                    for f, info in inv["fields"].items():
                        pat = str(Path(args.realtime_root) / rt["layout"].format(
                            case=case, yyyymm=f"{y}{m:02d}", member=k, realm=info["realm"], length=length,
                            var=info["var"]))
                        rt_tasks.append(("realtime", conf, case, y, m, k, f, info, pat, nlead))
                    case_tasks.append(("realtime", conf, case, y, m, k, str(Path(args.case_root) / exp["case_layout"].format(
                        case=case, yyyymm=f"{y}{m:02d}", member=k))))

    with ProcessPoolExecutor(args.workers) as pool:
        files = pd.DataFrame(list(pool.map(check_file, file_tasks, chunksize=32)))
        print(f"hindcast files: {len(files)} ({time.time() - t0:.0f} s)", flush=True)
        rtf = pd.DataFrame(list(pool.map(check_file, rt_tasks, chunksize=32)))
        hist = pd.DataFrame(list(pool.map(ocean_history, hist_tasks, chunksize=8)))
        prov_rows = list(pool.map(case_provenance, case_tasks, chunksize=8))
    print(f"all checks done ({time.time() - t0:.0f} s)", flush=True)
    # namelist keys whose normalized value is not the same in every surviving case
    nmls = [r.pop("_nml", None) for r in prov_rows]
    prov = pd.DataFrame(prov_rows)
    have_nml = [(r, n) for r, n in zip(prov_rows, nmls) if n]
    keys_all = sorted(set().union(*[n.keys() for _, n in have_nml])) if have_nml else []
    vary = [k for k in keys_all if len({n.get(k) for _, n in have_nml}) > 1]
    nml_rows = [{"kind": r["kind"], "system": r["system"], "init_year": r["init_year"], "init_month": r["init_month"],
                 "member": r["member"], "key": k, "value": n.get(k)} for r, n in have_nml for k in vary]
    nml_var = pd.DataFrame(nml_rows, columns=["kind", "system", "init_year", "init_month", "member", "key", "value"])
    nml_var.to_csv(out / "namelist_varying.csv", index=False)
    files.to_csv(out / "hindcast_files.csv", index=False)
    rtf.to_csv(out / "realtime_files.csv", index=False)
    hist.to_csv(out / "ocean_history.csv", index=False)
    prov.to_csv(out / "case_provenance.csv", index=False)

    # one row per system x start: members complete for every field, native history, forcing
    keys = ["system", "init_year", "init_month"]
    ok = files.assign(ok=files.status.eq("ok")).groupby(keys + ["member"]).ok.all().groupby(keys).sum().rename("members_all_fields_ok")
    hok = hist.assign(ok=hist.status.eq("ok")).groupby(keys).ok.sum().rename("members_ocean_history_ok")
    hp = prov[prov.kind == "hindcast"]
    ex = hp.groupby(keys).exists.sum().rename("members_with_case_dir")
    forc = hp[hp.exists].groupby(keys).forcing.agg(lambda x: ",".join(sorted(set(v for v in x if v)))).rename("forcing")
    ver = hp[hp.exists].groupby(keys).model_version.agg(lambda x: ",".join(sorted(set(v for v in x if v)))).rename("model_version")
    summary = pd.concat([ok, hok, ex, forc, ver], axis=1).reset_index()
    summary["nlead"] = summary.apply(lambda r: exp["strategies"][r.system]["nlead"], axis=1)
    summary.to_csv(out / "start_summary.csv", index=False)

    def counts(df):
        return df.groupby(["system", "init_month"]).agg(starts=("init_year", "nunique")).reset_index()

    lines = [f"# Forecast inventory ({time.strftime('%Y-%m-%d')})", "",
             f"Header reads of {len(files)} hindcast files, {len(rtf)} real-time files, {len(hist)} native ocean history "
             f"sets and {len(prov)} case directories. Roots: post `{args.hindcast_root}`, raw {raw_roots}, cases "
             f"`{args.case_root}`, real time `{args.realtime_root}`.", "",
             "## Hindcast starts", "", es.md(counts(files)), "",
             "## File status (hindcasts)", "", es.md(files.groupby(["system", "field", "status"]).size().unstack(fill_value=0)), "",
             "## File status (real time)", "", es.md(rtf.groupby(["system", "init_year", "status"]).size().unstack(fill_value=0)), "",
             "## Native ocean history (timeSeriesStatsMonthly)", "",
             es.md(hist.groupby(["system", "init_month", "status"]).size().unstack(fill_value=0)), "",
             "## Case provenance", "",
             es.md(prov.groupby(["kind", "system"]).agg(members=("exists", "size"), with_case_dir=("exists", "sum"))), ""]
    have = prov[prov.exists.astype(bool)]
    if len(have):
        lines += ["Code version and forcing among the surviving case directories:", "",
                  es.md(have.groupby(["kind", "system", "model_version", "forcing"], dropna=False).size().rename("members")), ""]
        bad = have[(have.ncdata_member_ok == False) | (have.ncdata_date_ok == False)]  # noqa: E712
        lines += [f"Atmosphere IC file not matching its member or date: {len(bad)}.", ""]
        lines += [f"SourceMods (non-README files): {dict(have.sourcemods.fillna('').value_counts())}.", ""]
    if len(nml_var):
        grp = (nml_var.assign(value=nml_var.value.fillna("<absent>").str.slice(0, 90))
               .groupby(["key", "kind", "system", "value"]).member.size().rename("cases").reset_index())
        lines += ["## Namelist keys that differ between cases", "",
                  f"Resolved CaseDocs namelists ({', '.join(NAMELISTS)}) and SourceMods files of the surviving case "
                  "directories, after replacing the case name, start date and member. One row per distinct value; "
                  "full detail in namelist_varying.csv.", "", es.md(grp), ""]
    (out / "inventory_report.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {out} ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
