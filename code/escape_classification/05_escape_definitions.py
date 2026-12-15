#!/usr/bin/env python3
"""
05_escape_definitions.py

Rebuild fire-escape measures under alternative definitions from the scar-level
detail written by 03_classify_fires.py with ESCAPE_DETAIL=1, without re-running
the classification.

Input (out_dir from 03):
  detail/scars_YYYY_MM.csv.gz          scar_id, n_pixels, area_m2, n_properties, ...
  detail/scar_property_YYYY_MM.csv.gz  scar_id, state, prop_row, overlap_m2
  detail/scar_muni_YYYY_MM.csv.gz      scar_id, code_muni, intersection_area_m2, covered_m2
  detail/car_properties_<UF>.csv.gz    state, prop_row, cod_imovel, status, tipo,
                                       created, area_decl_ha, area_geom_m2, is_valid
  fire_escape_classification_monthly.csv  (03's own output, for the D0 check)

Definitions (a scar is escaped if it involves >= 2 qualifying properties,
contained if exactly 1, uncovered if 0; area is attributed to municipalities
with the scar x municipality intersection areas, as in 03):
  D0_base      all properties, any overlap (intersects); reproduces 03 exactly
  D1_noCA      drop cancelled registrations (status CA)
  D2_ov1px     D1 + a property counts only if it overlaps the scar by >= 1
               MODIS pixel (0.2147 km2); removes boundary touches and slivers
               within MODIS geolocation error
  D3_ovhalfpx  D1 + overlap >= 0.5 pixel
  D6_ov5px     D1 + overlap >= 5 pixels (1.07 km2); sensitivity check
               (Jared, 2026-12-15). Excludes properties under 5 px and
               favours large fires, so it partly measures fire size
  D4_date      D1 + property registered (created) on or before the end of the
               fire month
  D5_spill     D1, plus a scar on exactly 1 property that also burned >= 1
               pixel of land with no CAR polygon counts as escaped (spread off
               a registered property). Uncovered area uses coverage by ALL
               statuses (union over CA too; an approximation for D1).

Output: out_dir/definitions/escape_quarterly_<DEF>.csv, same columns as
04_aggregate_to_panel.py's escape_quarterly.csv, plus covered_fire_area_km2
(CAR-covered part of the municipality's fire area, all statuses), and
out_dir/definitions/car_muni_summary.csv (CAR property size by municipality).

Usage:
  python 05_escape_definitions.py --esc_dir output/escape_national
"""

import argparse
import glob
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PIXEL_AREA_M2 = 463.31271653 ** 2   # same as 03_classify_fires.py

DEFINITIONS = ["D0_base", "D1_noCA", "D2_ov1px", "D3_ovhalfpx", "D4_date",
               "D5_spill", "D6_ov5px"]


def month_to_quarter(month):
    return (month - 1) // 3 + 1


def load_properties(detail_dir):
    files = sorted(glob.glob(str(detail_dir / "car_properties_*.csv.gz")))
    assert files, f"no car_properties_*.csv.gz in {detail_dir}"
    props = []
    for f in files:
        p = pd.read_csv(f, usecols=["state", "prop_row", "cod_imovel", "status",
                                    "created", "area_geom_m2"],
                        dtype={"state": str, "cod_imovel": str, "status": str,
                               "created": str})
        props.append(p)
        print(f"  {Path(f).name}: {len(p):,} properties, "
              f"{(p.status == 'CA').sum():,} cancelled")
    props = pd.concat(props, ignore_index=True)
    assert not props.duplicated(["state", "prop_row"]).any(), \
        "duplicate (state, prop_row) in property tables"
    # creation date: WFS gives ISO timestamps, the portal gives YYYY-MM-DD
    props["created_date"] = pd.to_datetime(props["created"].str[:10],
                                           errors="coerce")
    n_bad = props["created_date"].isna().sum()
    print(f"  {len(props):,} properties; {n_bad:,} with unparseable created")
    if n_bad > 0.01 * len(props):
        raise ValueError(f"{n_bad} unparseable creation dates (> 1%)")
    return props


def car_muni_summary(props):
    """CAR property size by municipality (IBGE code is in cod_imovel)."""
    p = props.copy()
    p["code_muni"] = pd.to_numeric(p["cod_imovel"].str.split("-").str[1],
                                   errors="coerce")
    p = p[p["status"] != "CA"]
    p["area_ha"] = p["area_geom_m2"] / 1e4
    p["lt_1px"] = p["area_geom_m2"] < PIXEL_AREA_M2
    p["lt_5px"] = p["area_geom_m2"] < 5 * PIXEL_AREA_M2
    out = (p.groupby("code_muni")
           .agg(n_properties=("area_ha", "size"),
                median_area_ha=("area_ha", "median"),
                p25_area_ha=("area_ha", lambda x: x.quantile(0.25)),
                share_lt_1px=("lt_1px", "mean"),
                share_lt_5px=("lt_5px", "mean"),
                total_area_ha=("area_ha", "sum"))
           .reset_index())
    return out


def classify_month(scars, pairs, props_idx, year, month):
    """Per-scar n_properties and class under every definition."""
    month_end = pd.Timestamp(year=year, month=month, day=1) + pd.offsets.MonthEnd(0)
    pr = pairs.merge(props_idx, on=["state", "prop_row"], how="left",
                     validate="many_to_one")
    assert pr["status"].notna().all() or pr.empty, \
        "scar_property rows without a matching property"
    not_ca = pr["status"] != "CA"
    rules = {
        "D0_base": np.ones(len(pr), dtype=bool),
        "D1_noCA": not_ca.values,
        "D2_ov1px": (not_ca & (pr["overlap_m2"] >= PIXEL_AREA_M2)).values,
        "D3_ovhalfpx": (not_ca & (pr["overlap_m2"] >= 0.5 * PIXEL_AREA_M2)).values,
        "D4_date": (not_ca & (pr["created_date"] <= month_end)).values,
        "D6_ov5px": (not_ca & (pr["overlap_m2"] >= 5 * PIXEL_AREA_M2)).values,
    }
    out = scars[["scar_id", "area_m2"]].copy()
    for d, keep in rules.items():
        n = pr.loc[keep].groupby("scar_id").size()
        out[f"n_{d}"] = out["scar_id"].map(n).fillna(0).astype(int)
    out["n_D5_spill"] = out["n_D1_noCA"]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--esc_dir", default="output/escape_national")
    args = ap.parse_args()
    esc = Path(args.esc_dir)
    detail_dir = esc / "detail"
    out_dir = esc / "definitions"
    out_dir.mkdir(exist_ok=True)

    print("Loading CAR property tables...")
    props = load_properties(detail_dir)
    car_muni_summary(props).to_csv(out_dir / "car_muni_summary.csv", index=False)
    props_idx = props[["state", "prop_row", "status", "created_date"]]

    monthly_main = pd.read_csv(esc / "fire_escape_classification_monthly.csv")
    failed_by_month = (monthly_main.groupby(["year", "month"])["n_failed_tiles"]
                       .max() if "n_failed_tiles" in monthly_main.columns
                       else None)

    scar_files = sorted(glob.glob(str(detail_dir / "scars_*.csv.gz")))
    assert scar_files, "no scar detail files"
    print(f"{len(scar_files)} months of scar detail")

    rows = []  # municipality-month rows, all definitions
    for f in scar_files:
        tag = Path(f).name[len("scars_"):-len(".csv.gz")]
        year, month = int(tag[:4]), int(tag[5:7])
        scars = pd.read_csv(f)
        pairs = pd.read_csv(detail_dir / f"scar_property_{tag}.csv.gz",
                            dtype={"state": str})
        smuni = pd.read_csv(detail_dir / f"scar_muni_{tag}.csv.gz")
        if scars.empty or smuni.empty:
            continue
        # D0 must reproduce 03's own n_properties exactly
        cls = classify_month(scars, pairs, props_idx, year, month)
        chk = scars.set_index("scar_id")["n_properties"]
        assert (cls.set_index("scar_id")["n_D0_base"] == chk).all(), \
            f"{tag}: D0 n_properties differs from 03"

        # Brazil-clipped uncovered area per scar (all-status coverage)
        unc = (smuni["intersection_area_m2"] - smuni["covered_m2"]).groupby(
            smuni["scar_id"]).sum()
        cls["uncovered_m2"] = cls["scar_id"].map(unc).fillna(0.0)

        m = smuni.merge(cls, on="scar_id", how="left", validate="many_to_one")
        assert m["area_m2"].notna().all(), f"{tag}: scar_muni scar not in scars"
        for d in DEFINITIONS:
            n = m[f"n_{d}"]
            klass = np.where(n >= 2, "escaped",
                             np.where(n == 1, "contained", "uncovered"))
            if d == "D5_spill":
                spill = (n == 1) & (m["uncovered_m2"] >= PIXEL_AREA_M2)
                klass = np.where(spill, "escaped", klass)
            m[f"class_{d}"] = klass

        base = m.groupby("code_muni").agg(
            n_scars=("scar_id", "nunique"),
            area_total_km2=("intersection_area_m2", "sum"),
            covered_fire_area_km2=("covered_m2", "sum"))
        base["area_total_km2"] /= 1e6
        base["covered_fire_area_km2"] /= 1e6
        # max scar area uses the FULL scar area (as in 03)
        base["max_scar_area_km2"] = (m.drop_duplicates(["code_muni", "scar_id"])
                                     .groupby("code_muni")["area_m2"].max() / 1e6)
        for d in DEFINITIONS:
            agg = base.copy()
            for cl in ("escaped", "contained", "uncovered"):
                sel = m[m[f"class_{d}"] == cl]
                agg[f"n_{cl}"] = sel.groupby("code_muni")["scar_id"].nunique()
                agg[f"area_{cl}_km2"] = (sel.groupby("code_muni")
                                         ["intersection_area_m2"].sum() / 1e6)
            agg["max_properties_crossed"] = m.groupby("code_muni")[f"n_{d}"].max()
            agg = agg.fillna({c: 0 for c in agg.columns
                              if c.startswith(("n_", "area_"))}).reset_index()
            agg["definition"] = d
            agg["year"] = year
            agg["month"] = month
            rows.append(agg)
        print(f"  {tag}: {len(scars):,} scars, {len(pairs):,} scar-property pairs")

    allm = pd.concat(rows, ignore_index=True)

    # D0 must reproduce 03's municipality-month output
    d0 = allm[allm.definition == "D0_base"]
    k = ["code_muni", "year", "month"]
    cmp = d0.merge(monthly_main, on=k, suffixes=("", "_03"), how="outer",
                   indicator=True)
    assert (cmp["_merge"] == "both").all(), \
        f"D0 vs 03 municipality-months differ: {cmp['_merge'].value_counts()}"
    for c in ["n_scars", "n_escaped", "n_contained", "n_uncovered"]:
        assert (cmp[c] == cmp[c + "_03"]).all(), f"D0 {c} differs from 03"
    for c in ["area_total_km2", "area_escaped_km2", "area_contained_km2",
              "area_uncovered_km2"]:
        assert np.allclose(cmp[c], cmp[c + "_03"], rtol=1e-6, atol=1e-9), \
            f"D0 {c} differs from 03"
    print("D0 reproduces 03's monthly output: OK")

    allm["quarter"] = allm["month"].apply(month_to_quarter)
    if failed_by_month is not None:
        allm = allm.merge(failed_by_month.rename("n_failed_tiles").reset_index(),
                          on=["year", "month"], how="left")
        allm["n_failed_tiles"] = allm["n_failed_tiles"].fillna(0)
    else:
        allm["n_failed_tiles"] = 0

    for d in DEFINITIONS:
        q = (allm[allm.definition == d]
             .groupby(["code_muni", "year", "quarter"])
             .agg(n_total_scars=("n_scars", "sum"),
                  n_escaped_scars=("n_escaped", "sum"),
                  n_contained_scars=("n_contained", "sum"),
                  n_uncovered_scars=("n_uncovered", "sum"),
                  total_fire_area_km2=("area_total_km2", "sum"),
                  escaped_area_km2=("area_escaped_km2", "sum"),
                  contained_area_km2=("area_contained_km2", "sum"),
                  uncovered_area_km2=("area_uncovered_km2", "sum"),
                  max_scar_km2=("max_scar_area_km2", "max"),
                  max_properties_crossed=("max_properties_crossed", "max"),
                  n_failed_tiles=("n_failed_tiles", "sum"),
                  covered_fire_area_km2=("covered_fire_area_km2", "sum"))
             .reset_index())
        q["pct_escaped"] = np.where(q.total_fire_area_km2 > 0,
                                    q.escaped_area_km2 / q.total_fire_area_km2, 0.0)
        q["escaped_binary"] = (q.n_escaped_scars > 0).astype(int)
        q["escaped_intensive"] = np.log1p(q.escaped_area_km2)
        q["contained_binary"] = (q.n_contained_scars > 0).astype(int)
        gap = (q.escaped_area_km2 + q.contained_area_km2 + q.uncovered_area_km2
               - q.total_fire_area_km2).abs().max()
        assert gap < 1e-6, f"{d}: area components do not add up ({gap})"
        q.to_csv(out_dir / f"escape_quarterly_{d}.csv", index=False)
        tot = q.total_fire_area_km2.sum()
        print(f"  {d}: escaped {q.escaped_area_km2.sum() / tot:.3f}, "
              f"contained {q.contained_area_km2.sum() / tot:.3f}, "
              f"uncovered {q.uncovered_area_km2.sum() / tot:.3f} of fire area")
    print(f"Wrote {len(DEFINITIONS)} definitions to {out_dir}")


if __name__ == "__main__":
    main()
