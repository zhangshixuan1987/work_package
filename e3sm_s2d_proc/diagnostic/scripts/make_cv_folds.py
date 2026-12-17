#!/usr/bin/env python
"""Write the cross-validation membership tables (configs/cv.yaml) and their checks.

    python make_cv_folds.py --output-dir DIR

DIR/cv_<scheme>_membership.csv (39-year May/Nov, both strategies) and DIR/cv_fourseason_membership.csv
(Reanalysis Feb/May/Aug/Nov, the 16 selected years; configs/cv.yaml four_season): one row per (fold_year, strategy, init_month, init_year) with
role (verify / train / excluded), reason, and the case's target interval. All members of a case
share its role. DIR/cv_folds_report.md: checks, membership hashes and example folds.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # diagnostic/
from util import enso_cv as cv  # noqa: E402
from util import enso_study as es  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--examples", type=int, nargs="*", default=[1980, 1981, 1999, 2017, 2018])
    args = p.parse_args(argv)
    cfg, exp = es.load_config("cv"), es.load_config("experiments")
    strategies = list(exp["strategies"])
    s0 = exp["strategies"][strategies[0]]
    years = list(range(cfg["archive_years"][0], cfg["archive_years"][1] + 1))
    cases = cv.cases_table(strategies, s0["init_months"], years)
    leads = tuple(cfg["target_leads"])
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    lines = ["# Cross-validation folds", "",
             f"Cases: {len(cases)} = {len(strategies)} strategies x {len(s0['init_months'])} start months x {len(years)} years "
             f"({years[0]}-{years[-1]}); all {s0['members']} members of a case share its role.",
             f"Target interval of a case: valid months of leads {leads[0]}-{leads[1]}.", ""]
    nfail = 0
    for name, sch in cfg["schemes"].items():
        t = cv.fold_membership(cases, sch["exclude_radius"], sch["purge_target_overlap"], leads)
        t.to_csv(out / f"cv_{name}_membership.csv", index=False)
        problems = cv.check_membership(t, cases, leads, sch["exclude_radius"], sch["purge_target_overlap"])
        nfail += len(problems)
        ntrain = t[t.role == "train"].groupby(["fold_year", "strategy", "init_month"]).size()
        lines += [f"## Scheme `{name}` (exclude radius {sch['exclude_radius']}, purge target overlap "
                  f"{sch['purge_target_overlap']})", "",
                  f"- Membership checks: {'PASS' if not problems else 'FAIL: ' + '; '.join(problems)}",
                  f"- Membership hash (sha256): `{cv.membership_hash(t)}`",
                  f"- Training starts per fold, strategy and start month: {ntrain.min()} to {ntrain.max()}",
                  "- Exclusions (case x fold): " + ", ".join(
                      f"{k}: {v}" for k, v in t[t.role == "excluded"].reason.str.extract(
                          r"^(target overlap|init year within \d+)")[0].value_counts().items()), ""]
        for fy in args.examples:
            f = t[(t.fold_year == fy) & (t.strategy == strategies[0]) & (t.role != "train")]
            same = (t[(t.fold_year == fy) & (t.strategy == strategies[0])].role.values
                    == t[(t.fold_year == fy) & (t.strategy == strategies[1])].role.values).all()
            lines += [f"### Fold {fy} ({strategies[0]}; {strategies[1]} identical: {bool(same)})", "",
                      "| init | target | role | reason |", "|---|---|---|---|"]
            lines += [f"| {r.init_year}-{r.init_month:02d} | {r.target} | {r.role} | {r.reason} |" for r in f.itertuples()]
            lines += [f"", f"Training: {len(t[(t.fold_year == fy) & (t.strategy == strategies[0]) & (t.role == 'train')])} starts "
                      f"(May {len(cv.training_years(t, fy, strategies[0], 5))}, Nov {len(cv.training_years(t, fy, strategies[0], 11))})", ""]
    # Four-season sample (Experiment C): one strategy, four start months, the selected years only
    fs = cfg["four_season"]
    sch = cfg["schemes"][fs["scheme"]]
    fyears = exp["extra_starts"][fs["strategy"]]["years"]
    fcases = cv.cases_table([fs["strategy"]], fs["init_months"], fyears)
    t = cv.fold_membership(fcases, sch["exclude_radius"], sch["purge_target_overlap"], leads)
    t.to_csv(out / "cv_fourseason_membership.csv", index=False)
    problems = cv.check_membership(t, fcases, leads, sch["exclude_radius"], sch["purge_target_overlap"])
    nfail += len(problems)
    ntrain = t[t.role == "train"].groupby(["fold_year", "init_month"]).size().unstack()
    lines += [f"## Four-season sample (`{fs['scheme']}` rules; {fs['strategy']}, start months {fs['init_months']}, "
              f"{len(fyears)} years)", "",
              f"Cases: {len(fcases)}. Years: {', '.join(map(str, fyears))}.", "",
              f"- Membership checks: {'PASS' if not problems else 'FAIL: ' + '; '.join(problems)}",
              f"- Membership hash (sha256): `{cv.membership_hash(t)}`",
              f"- Training starts per fold and start month: {int(ntrain.min().min())} to {int(ntrain.max().max())}",
              "- Exclusions (case x fold): " + ", ".join(
                  f"{k}: {v}" for k, v in t[t.role == "excluded"].reason.str.extract(
                      r"^(target overlap|init year within \d+)")[0].value_counts().items()), "",
              "Training starts per fold (rows) and start month (columns):", "",
              "| fold | " + " | ".join(str(m) for m in ntrain.columns) + " |",
              "|---|" + "---|" * len(ntrain.columns)]
    lines += [f"| {fy} | " + " | ".join(str(int(v)) for v in r) + " |" for fy, r in ntrain.iterrows()]
    lines += [""]
    (out / "cv_folds_report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return int(nfail > 0)


if __name__ == "__main__":
    sys.exit(main())
