#!/usr/bin/env python3
"""
03_scar_diagnostics.py: scar-level diagnostics on sample months (Roar job B, part 2).

The classifier saves only municipality-month aggregates, so this script rebuilds
scars for a few months using the classifier's own functions
(read_mcd64a1_hdf, vectorize_burn_scars, merge_cross_tile_scars, TILE_STATE_MAP),
joins them to CAR exactly as classify_scars does (intersects; count of matched
rows), and measures:

  D6 (C-106, C-105)  escaped scars: is the label driven by duplicate/overlapping
                     CAR claims, by single pixels, or by sliver contacts?
                     Share of escaped area that survives minimum-overlap rules.
  D7 (C-105)         contained scars: share of scar area OUTSIDE the one
                     matched polygon (fire leaving a property for unregistered land).
                     CAR polygon size distribution by state.
  D8 (C-112)         share of month-t scar area touching a month t-1 scar.

Checkpointed per month (scars_YYYY_MM.gpkg + per-scar CSVs). Re-running skips
finished months.

Usage:
  python 03_scar_diagnostics.py --base /storage/work/jfe4/forest_fires_and_trafficking
  python 03_scar_diagnostics.py --months 2019-08 2019-09
"""

import argparse
import hashlib
import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

# Hard-coded copies, checked against the classifier at runtime
MODIS_CRS = "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"
PIXEL_AREA_M2 = 463.31271653 ** 2

DEFAULT_MONTHS = ["2015-08", "2015-09", "2019-07", "2019-08", "2019-09", "2019-10",
                  "2022-08", "2022-09"]
OVERLAP_SAME_CLAIM = 0.5    # two CAR polygons overlapping > 50% of the smaller = same claim
MAX_PAIRWISE = 50           # skip pairwise overlap clustering above this many matched polygons
REL_THRESH = [0.01, 0.10, 0.25]           # share of scar area inside the 2nd-largest polygon
ABS_THRESH_PIX = [0.5, 1.0]               # intersection area in MODIS pixels


# ---------------------------------------------------------------------------
# Metric functions (no HDF / pyhdf dependency; exercised by the synthetic test)
# ---------------------------------------------------------------------------
def match_scars_to_car(scars, car_m):
    """Pairs (scar_id, car_idx, inter_m2) for every scar-polygon intersection.
    Same predicate as 03_classify_fires.classify_scars (intersects)."""
    j = gpd.sjoin(scars[["scar_id", "geometry"]], car_m[["car_idx", "geometry"]],
                  how="inner", predicate="intersects")
    if j.empty:
        return pd.DataFrame(columns=["scar_id", "car_idx", "inter_m2"])
    scar_geom = scars.set_index("scar_id").geometry.loc[j["scar_id"].values].values
    car_geom = car_m.set_index("car_idx").geometry.loc[j["car_idx"].values].values
    inter = gpd.GeoSeries(scar_geom, crs=scars.crs).intersection(
        gpd.GeoSeries(car_geom, crs=scars.crs))
    return pd.DataFrame({"scar_id": j["scar_id"].values, "car_idx": j["car_idx"].values,
                         "inter_m2": inter.area.values})


def classify_from_pairs(scars, pairs):
    n_props = pairs.groupby("scar_id").size()
    out = scars[["scar_id", "n_pixels", "area_m2"]].copy()
    out["n_properties"] = out["scar_id"].map(n_props).fillna(0).astype(int)
    out["classification"] = np.where(out["n_properties"] > 1, "escaped",
                                     np.where(out["n_properties"] == 1, "contained", "uncovered"))
    return out


def n_claim_clusters(car_geoms):
    """Union-find over polygons: exact duplicates and >50% overlaps merge."""
    k = len(car_geoms)
    parent = list(range(k))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    hashes = [hashlib.md5(g.normalize().wkb).hexdigest() for g in car_geoms]
    areas = [g.area for g in car_geoms]
    for a in range(k):
        for b in range(a + 1, k):
            same = hashes[a] == hashes[b]
            if not same and car_geoms[a].intersects(car_geoms[b]):
                ov = car_geoms[a].intersection(car_geoms[b]).area
                same = ov > OVERLAP_SAME_CLAIM * max(min(areas[a], areas[b]), 1e-9)
            if same:
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
    n_dup_exact = k - len(set(hashes))
    return len({find(i) for i in range(k)}), n_dup_exact


def escaped_metrics(cls, pairs, car_m):
    """Per escaped scar: overlap-driven?, single pixel?, survives min-overlap rules?"""
    esc = cls[cls["classification"] == "escaped"]
    geom_by_idx = car_m.set_index("car_idx").geometry
    rows = []
    for sid, g in pairs[pairs["scar_id"].isin(esc["scar_id"])].groupby("scar_id"):
        s = esc[esc["scar_id"] == sid].iloc[0]
        inter_sorted = np.sort(g["inter_m2"].values)[::-1]
        second = inter_sorted[1] if len(inter_sorted) > 1 else 0.0
        row = {"scar_id": sid, "area_m2": s["area_m2"], "n_pixels": s["n_pixels"],
               "n_properties": len(g), "single_pixel": s["n_pixels"] == 1,
               "second_inter_m2": second}
        for t in REL_THRESH:
            row[f"esc_rel_{int(t*100)}"] = int((g["inter_m2"] >= t * s["area_m2"]).sum() >= 2)
        for t in ABS_THRESH_PIX:
            row[f"esc_abs_{t}px"] = int((g["inter_m2"] >= t * PIXEL_AREA_M2).sum() >= 2)
        if len(g) <= MAX_PAIRWISE:
            ncl, ndup = n_claim_clusters(list(geom_by_idx.loc[g["car_idx"].values].values))
            row["n_claim_clusters"] = ncl
            row["n_exact_duplicates"] = ndup
            row["overlap_driven"] = int(ncl <= 1)
        else:
            row["n_claim_clusters"] = np.nan
            row["n_exact_duplicates"] = np.nan
            row["overlap_driven"] = np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def contained_metrics(cls, pairs):
    con = cls[cls["classification"] == "contained"][["scar_id", "area_m2", "n_pixels"]]
    p = pairs[pairs["scar_id"].isin(con["scar_id"])][["scar_id", "inter_m2"]]
    out = con.merge(p, on="scar_id", how="left")
    out["outside_share"] = (1.0 - out["inter_m2"] / out["area_m2"]).clip(lower=0.0, upper=1.0)
    return out


def cross_month_touch(scars_t, scars_prev):
    """Share of month-t scar area whose scar touches any month t-1 scar."""
    if scars_t.empty or scars_prev.empty:
        return np.nan, 0
    j = gpd.sjoin(scars_t[["scar_id", "geometry"]], scars_prev[["geometry"]],
                  how="inner", predicate="intersects")
    touched = scars_t["scar_id"].isin(j["scar_id"].unique())
    return float(scars_t.loc[touched, "area_m2"].sum() / scars_t["area_m2"].sum()), int(touched.sum())


def summarise_escaped(df):
    if df.empty:
        return {}
    w = df["area_m2"]
    out = {"n_escaped": len(df), "escaped_area_km2": w.sum() / 1e6,
           "share_single_pixel_n": df["single_pixel"].mean(),
           "share_single_pixel_area": (w * df["single_pixel"]).sum() / w.sum()}
    od = df.dropna(subset=["overlap_driven"])
    out["share_overlap_driven_area"] = ((od["area_m2"] * od["overlap_driven"]).sum() / od["area_m2"].sum()
                                        if len(od) else np.nan)
    out["share_overlap_driven_n"] = od["overlap_driven"].mean() if len(od) else np.nan
    out["n_skipped_pairwise"] = int(df["overlap_driven"].isna().sum())
    for c in [c for c in df.columns if c.startswith("esc_rel_") or c.startswith("esc_abs_")]:
        out[f"area_surviving_{c}"] = (w * df[c]).sum() / w.sum()
    return out


# ---------------------------------------------------------------------------
# Real-data pipeline (needs the classifier module and its dependencies)
# ---------------------------------------------------------------------------
def load_classifier(base):
    path = base / "code/escape_classification/03_classify_fires.py"
    spec = importlib.util.spec_from_file_location("classify_fires", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.MODIS_CRS == MODIS_CRS, "MODIS_CRS differs from classifier"
    assert abs(mod.PIXEL_AREA_M2 - PIXEL_AREA_M2) < 1e-6, "PIXEL_AREA_M2 differs from classifier"
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="/storage/work/jfe4/forest_fires_and_trafficking")
    ap.add_argument("--months", nargs="+", default=DEFAULT_MONTHS)
    args = ap.parse_args()

    base = Path(args.base)
    data_dir = base / "code/escape_classification/data"
    out_dir = base / "replication/escape/diagnostics/output/scars"
    out_dir.mkdir(parents=True, exist_ok=True)
    cf = load_classifier(base)

    months = sorted(tuple(int(x) for x in m.split("-")) for m in args.months)
    hdf_groups = defaultdict(list)
    for p in sorted((data_dir / "mcd64a1").rglob("*.hdf")):
        parsed = cf.parse_hdf_filename(p)
        if parsed and (parsed[0], parsed[1]) in months:
            hdf_groups[(parsed[0], parsed[1])].append((p, parsed[2]))

    car_cache = {}      # state -> GeoDataFrame in MODIS CRS with car_idx
    next_idx = 0
    poly_area_rows = []

    for (y, mo) in months:
        tag = f"{y}_{mo:02d}"
        gpkg = out_dir / f"scars_{tag}.gpkg"
        if gpkg.exists() and (out_dir / f"d6_escaped_{tag}.csv").exists():
            print(f"{tag}: checkpoint exists, skipping")
            continue
        files = hdf_groups.get((y, mo), [])
        print(f"\n{tag}: {len(files)} tiles")
        if not files:
            continue

        month_scars, states, failed = [], set(), []
        for p, tile in files:
            states.update(cf.TILE_STATE_MAP.get(tile, []))
            try:
                arr, transform, _ = cf.read_mcd64a1_hdf(str(p))
                s = cf.vectorize_burn_scars(arr, transform, min_pixels=1)
                if not s.empty:
                    month_scars.append(s)
            except Exception as e:
                failed.append(tile)
                print(f"  {tile}: FAILED {e}")
        if not month_scars:
            continue
        if len(month_scars) > 1:
            scars = cf.merge_cross_tile_scars(month_scars)
        else:
            scars = month_scars[0].copy()
            scars["scar_id"] = range(1, len(scars) + 1)

        for st in sorted(states):
            if st in car_cache:
                continue
            g = cf.load_car_for_states(str(data_dir / "car"), [st])
            if g.empty:
                continue
            g = g[["geometry"]].to_crs(MODIS_CRS)
            g["geometry"] = g.geometry.make_valid()
            g["car_idx"] = np.arange(next_idx, next_idx + len(g))
            next_idx += len(g)
            car_cache[st] = g
            a = g.geometry.area / 1e4   # hectares (sinusoidal is equal-area)
            q = a.quantile([0.1, 0.25, 0.5, 0.75, 0.9]).values
            poly_area_rows.append({"uf": st, "n_polygons": len(g), "ha_p10": q[0], "ha_p25": q[1],
                                   "ha_p50": q[2], "ha_p75": q[3], "ha_p90": q[4]})
        car_m = (gpd.GeoDataFrame(pd.concat([car_cache[s] for s in states if s in car_cache],
                                            ignore_index=True), crs=MODIS_CRS)
                 if any(s in car_cache for s in states) else gpd.GeoDataFrame(columns=["car_idx", "geometry"], crs=MODIS_CRS))

        pairs = match_scars_to_car(scars, car_m) if len(car_m) else pd.DataFrame(columns=["scar_id", "car_idx", "inter_m2"])
        cls = classify_from_pairs(scars, pairs)
        esc = escaped_metrics(cls, pairs, car_m)
        con = contained_metrics(cls, pairs)
        esc.to_csv(out_dir / f"d6_escaped_{tag}.csv", index=False)
        con.to_csv(out_dir / f"d7_contained_{tag}.csv", index=False)
        scars.merge(cls[["scar_id", "classification", "n_properties"]], on="scar_id").to_file(gpkg, driver="GPKG")
        print(f"  scars {len(scars):,}: " + ", ".join(f"{k} {v}" for k, v in cls['classification'].value_counts().items())
              + (f"; failed tiles {failed}" if failed else ""))

    if poly_area_rows:
        pd.DataFrame(poly_area_rows).to_csv(out_dir / "d7_car_polygon_area_by_state.csv", index=False)

    # ---------------- summaries across months ----------------
    d6_rows, d7_rows, d8_rows = [], [], []
    for (y, mo) in months:
        tag = f"{y}_{mo:02d}"
        f6, f7, fg = out_dir / f"d6_escaped_{tag}.csv", out_dir / f"d7_contained_{tag}.csv", out_dir / f"scars_{tag}.gpkg"
        if not f6.exists():
            continue
        e = pd.read_csv(f6)
        r = summarise_escaped(e)
        r["month"] = tag
        d6_rows.append(r)
        c = pd.read_csv(f7)
        if len(c):
            w = c["area_m2"]
            d7_rows.append({"month": tag, "n_contained": len(c),
                            "area_weighted_outside_share": (w * c["outside_share"]).sum() / w.sum(),
                            "share_area_outside_gt_25pct": (w * (c["outside_share"] > 0.25)).sum() / w.sum(),
                            "share_single_pixel_n": (c["n_pixels"] == 1).mean()})
        prev = (y, mo - 1) if mo > 1 else (y - 1, 12)
        fprev = out_dir / f"scars_{prev[0]}_{prev[1]:02d}.gpkg"
        if fg.exists() and fprev.exists():
            share, n = cross_month_touch(gpd.read_file(fg), gpd.read_file(fprev))
            d8_rows.append({"month": tag, "prev": f"{prev[0]}_{prev[1]:02d}",
                            "area_share_touching_prev_month": share, "n_scars_touching": n})
    pd.DataFrame(d6_rows).to_csv(out_dir.parent / "d6_escaped_summary.csv", index=False)
    pd.DataFrame(d7_rows).to_csv(out_dir.parent / "d7_contained_summary.csv", index=False)
    pd.DataFrame(d8_rows).to_csv(out_dir.parent / "d8_cross_month_summary.csv", index=False)
    print("Summaries written.")


if __name__ == "__main__":
    main()
