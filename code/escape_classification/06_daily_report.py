#!/usr/bin/env python3
"""
06_daily_report.py: daily (space-time) scars vs the monthly scars, for one
month (pilot, Part 2) or for every month (full run, Part 3). Read only.

Per scar set (monthly + each daily W), for the chosen months:
  - number of scars with area in the month(s)
  - whole-scar size distribution (km2: p50, p90, p99, max) and share of
    scars spanning > 1 month
  - D2 (no cancelled, overlap >= 1 px) share of burned area escaped /
    contained / uncovered (05_escape_definitions.py rules)
  - pilot only (--geom): of the area in monthly D2-escaped scars, the share
    that is escaped / contained / uncovered under the daily scars
Full run (--check_quarterly): total burned area per municipality-quarter
(D0 file) must equal the monthly run's (scar grouping cannot change area).

Usage:
  python 06_daily_report.py --monthly output/escape_national \\
     --daily output/escape_daily_pilot_W2 output/escape_daily_pilot_W4 ... \\
     --months 2019-08 --geom --out output/escape_daily_pilot_report.csv
"""
import argparse
import importlib.util
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("defs05", here / "05_escape_definitions.py")
d05 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d05)
PX = d05.PIXEL_AREA_M2


def d2_classes(esc_dir, year, month, props_idx):
    det = Path(esc_dir) / "detail"
    tag = f"{year}_{month:02d}"
    scars = pd.read_csv(det / f"scars_{tag}.csv.gz")
    pairs = pd.read_csv(det / f"scar_property_{tag}.csv.gz", dtype={"state": str})
    smuni = pd.read_csv(det / f"scar_muni_{tag}.csv.gz")
    cls = d05.classify_month(scars, pairs, props_idx, year, month)
    n = cls["n_D2_ov1px"]
    cls["d2"] = np.where(n >= 2, "escaped", np.where(n == 1, "contained", "uncovered"))
    a = smuni.groupby("scar_id")["intersection_area_m2"].sum()
    cls["area_in_brazil_m2"] = cls["scar_id"].map(a).fillna(0.0)
    pieces = det / f"scar_pieces_{tag}.csv.gz"
    if pieces.exists():
        p = pd.read_csv(pieces)
        cls["n_months"] = cls["scar_id"].map(p.set_index("scar_id")["n_months"])
    else:
        cls["n_months"] = 1
    return cls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--monthly", required=True)
    ap.add_argument("--daily", nargs="+", required=True)
    ap.add_argument("--months", nargs="+", required=True, help="YYYY-MM ... or 'all'")
    ap.add_argument("--geom", action="store_true")
    ap.add_argument("--check_quarterly", action="store_true")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    if args.months == ["all"]:
        months = [(y, m) for y in range(2012, 2025) for m in range(1, 13)]
    else:
        months = [tuple(int(x) for x in s.split("-")) for s in args.months]

    sets = {"monthly": args.monthly}
    for d in args.daily:
        sets[Path(d).name] = d
    rows = []
    cls_store = {}
    for name, esc in sets.items():
        props = d05.load_properties(Path(esc) / "detail")
        props_idx = props[["state", "prop_row", "status", "created_date"]]
        parts = []
        for (y, m) in months:
            if not (Path(esc) / "detail" / f"scars_{y}_{m:02d}.csv.gz").exists():
                continue
            c = d2_classes(esc, y, m, props_idx)
            c["year"], c["month"] = y, m
            parts.append(c)
        c = pd.concat(parts, ignore_index=True)
        cls_store[name] = c
        whole = c.drop_duplicates("scar_id")
        km2 = whole["area_m2"] / 1e6
        tot = c["area_in_brazil_m2"].sum()
        sh = c.groupby("d2")["area_in_brazil_m2"].sum() / tot
        rows.append({"scars": name, "n_scar_months": len(c), "n_scars": whole["scar_id"].nunique(),
                     "p50_km2": km2.quantile(.5), "p90_km2": km2.quantile(.9),
                     "p99_km2": km2.quantile(.99), "max_km2": km2.max(),
                     "share_multi_month": (whole["n_months"] > 1).mean(),
                     "burned_km2": tot / 1e6,
                     "d2_escaped": sh.get("escaped", 0), "d2_contained": sh.get("contained", 0),
                     "d2_uncovered": sh.get("uncovered", 0)})
        print(rows[-1], flush=True)

    if args.geom:
        (y, m), = months
        tag = f"{y}_{m:02d}"
        mg = gpd.read_file(Path(args.monthly) / "detail" / f"scar_geom_{tag}.gpkg")
        mc = cls_store["monthly"].set_index("scar_id")["d2"]
        mg = mg[mg["scar_id"].map(mc) == "escaped"][["geometry"]]
        esc_area = mg.geometry.area.sum()
        for r in rows[1:]:
            name = r["scars"]
            dg = gpd.read_file(Path(sets[name]) / "detail" / f"scar_geom_{tag}.gpkg")
            dg["d2"] = dg["scar_id"].map(cls_store[name].set_index("scar_id")["d2"])
            ov = gpd.overlay(mg, dg[["d2", "geometry"]], how="intersection")
            sh = ov.groupby("d2").geometry.apply(lambda g: g.area.sum()) / esc_area
            for k in ("escaped", "contained", "uncovered"):
                r[f"monthly_escaped_area_now_{k}"] = sh.get(k, 0.0)
            print(name, dict(sh), flush=True)

    if args.check_quarterly:
        k = ["code_muni", "year", "quarter"]
        mq = pd.read_csv(Path(args.monthly) / "definitions" / "escape_quarterly_D0_base.csv")
        for r in rows[1:]:
            dq = pd.read_csv(Path(sets[r["scars"]]) / "definitions" / "escape_quarterly_D0_base.csv")
            cmp = mq[k + ["total_fire_area_km2"]].merge(dq[k + ["total_fire_area_km2"]], on=k,
                                                         how="outer", suffixes=("_m", "_d"))
            miss = cmp.isna().any(axis=1).sum()
            diff = (cmp.total_fire_area_km2_m - cmp.total_fire_area_km2_d).abs()
            tol = 1e-4 * cmp.total_fire_area_km2_m.abs() + 1e-6
            r["quarters_unmatched"] = int(miss)
            r["max_abs_area_diff_km2"] = float(diff.max())
            print(f"{r['scars']}: {miss} unmatched municipality-quarters, max |diff| {diff.max():.3g} km2")
            if miss or (diff > tol).any():
                raise AssertionError(f"{r['scars']}: total burned area differs from the monthly run")
        print("Total burned area per municipality-quarter matches the monthly run: OK")

    pd.DataFrame(rows).to_csv(args.out, index=False)
    print(pd.DataFrame(rows).T.to_string())
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
