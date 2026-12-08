#!/usr/bin/env python
"""Build and check the U.S. climate-region weights on the 1x1 model/observation grid.

    python build_region_masks.py --output-dir DIR [--shapefile PATH]

Writes DIR/us_region_weights.nc (weight, fraction, cell_area; provenance in the attributes) and
DIR/us_region_checks.csv. Checks:
  * membership: 48 contiguous states, each in exactly one region, none of AK/HI/DC/territories;
  * every state of a region overlaps that region's weights (its representative point lies in a
    cell with weight);
  * total weight of each region against its geodesic polygon area (WGS84, pyproj.Geod);
  * CONUS weight (from the union polygon) against the sum of the nine regions, cell by cell;
  * fractions within [0, 1], and the regional fractions of a cell sum to at most 1.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # diagnostic/
from util import enso_study as es  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--shapefile")
    args = p.parse_args(argv)
    from pyproj import Geod
    from shapely.ops import unary_union

    reg = es.load_config("regions")
    regions, conus = reg["us_regions"], reg["conus"]
    grid = es.rc.model_grid()
    ds = es.us_region_weights(grid["lat"].values, grid["lon"].values, regions, conus, args.shapefile,
                              reg["weights"]["earth_radius_m"])
    states, path = es.natural_earth_states(args.shapefile)
    geod = Geod(ellps="WGS84")
    rows = []

    def add(check, ok, detail, region=""):
        rows.append({"check": check, "status": "PASS" if ok else "FAIL", "region": region, "detail": detail})

    problems = es.check_region_membership(regions, conus)
    add("state membership (48 contiguous, each once, no AK/HI/DC/territories)", not problems, "; ".join(problems) or "ok")
    usa = set(states)
    add("shapefile states not in any region are only the excluded ones",
        usa - {s for v in regions.values() for s in v["states"]} <= set(conus["excluded"]),
        "not assigned: " + ",".join(sorted(usa - {s for v in regions.values() for s in v["states"]})))

    lat, lon = ds["lat"].values, ds["lon"].values
    for name, cfg in regions.items():
        w = ds["weight"].sel(region=name).values
        bad = []
        for s in cfg["states"]:
            pt = states[s].representative_point()
            i = int(np.argmin(abs(lat - pt.y)))
            j = int(np.argmin(abs(lon - (pt.x % 360.0))))
            if w[i, j] <= 0:
                bad.append(s)
        add("each state's representative point lies in a weighted cell", not bad, ",".join(bad) or "ok", name)
        geo = abs(geod.geometry_area_perimeter(unary_union([states[s] for s in cfg["states"]]))[0])
        tot = float(w.sum())
        rel = tot / geo - 1.0
        add("total weight vs geodesic polygon area (|diff| < 1%)", abs(rel) < 0.01,
            f"weights {tot / 1e6:,.0f} km2, geodesic {geo / 1e6:,.0f} km2, diff {100 * rel:+.2f}%", name)
    geo = abs(geod.geometry_area_perimeter(unary_union([states[s] for v in regions.values() for s in v["states"]]))[0])
    tot = float(ds["weight"].sel(region="CONUS").sum())
    add("total weight vs geodesic polygon area (|diff| < 1%)", abs(tot / geo - 1) < 0.01,
        f"weights {tot / 1e6:,.0f} km2, geodesic {geo / 1e6:,.0f} km2, diff {100 * (tot / geo - 1):+.2f}%", "CONUS")

    nine = ds["weight"].sel(region=list(regions)).sum("region")
    cw = ds["weight"].sel(region="CONUS")
    d = float(abs(nine - cw).max())
    add("CONUS weights equal the sum of the nine regions, cell by cell (max |diff| < 0.1% of a cell)",
        d < 1e-3 * float(ds["cell_area"].max()), f"max |diff| {d:.3g} m2; totals {float(nine.sum()) / 1e6:,.0f} vs {float(cw.sum()) / 1e6:,.0f} km2", "CONUS")
    fr = ds["fraction"]
    fsum = fr.sel(region=list(regions)).sum("region")
    add("fractions within [0, 1]", bool((fr >= -1e-9).all() and (fr <= 1 + 1e-9).all()),
        f"min {float(fr.min()):.3g}, max {float(fr.max()):.6f}")
    add("regional fractions of a cell sum to <= 1", bool((fsum <= 1 + 1e-9).all()), f"max {float(fsum.max()):.6f}")
    for r in ds["region"].values:
        f = fr.sel(region=r)
        rows.append({"check": "cells", "status": "INFO", "region": str(r),
                     "detail": f"{int((f > 0).sum())} cells with weight, {int((f > 0.999).sum())} full, "
                               f"{int(((f > 0) & (f < 0.5)).sum())} below half"})

    sha = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    ds.attrs.update(
        regions="NOAA/NCEI nine U.S. climate regions (codes 101-109) and CONUS (110)",
        membership_source=reg["us_regions_source"]["name"],
        membership_status=reg["us_regions_source"]["membership_status"],
        codes_verified_from=reg["us_regions_source"]["codes_verified_from"],
        geometry="Natural Earth 10m admin_1_states_provinces_lakes", shapefile_sha256=sha,
        excluded=",".join(conus["excluded"]), created=time.strftime("%Y-%m-%d %H:%M"),
        script="diagnostic/scripts/enso_study/build_region_masks.py",
        states=";".join(f"{k}:{','.join(v['states'])}" for k, v in regions.items()))
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    ds.to_netcdf(out / "us_region_weights.nc")
    df = pd.DataFrame(rows)
    df.to_csv(out / "us_region_checks.csv", index=False)
    print(df.to_string(index=False, max_colwidth=110))
    return int((df.status == "FAIL").any())


if __name__ == "__main__":
    sys.exit(main())
