#!/usr/bin/env python3
"""
03c_classify_daily.py: escape classification with space-time (daily) burn
scars (Jared, 2026-12-16). Same inputs and same detail outputs as
03_classify_fires.py with ESCAPE_DETAIL=1, so 05_escape_definitions.py runs on
the output unchanged; only scar construction differs (03b_daily_scars.py).

Per month:
  1. read all tiles' Burn Date -> burned pixels with absolute burn day
  2. link with the open scars carried from earlier months (step_month);
     scars that can no longer grow are finished
  3. finished scars -> polygons: whole scar + one piece per calendar month
  4. classify each WHOLE scar against CAR (classify_scars, scar_detail_tables
     from 03, unchanged)
  5. each month's PIECES carry their scar's classification and go to that
     month's detail files; area is attributed by burn date
  6. a month's files are written once no open scar has pixels in it

Detail files (out_dir/detail, per calendar month, as in 03):
  scars_YYYY_MM        one row per scar with a piece in the month: WHOLE-scar
                       n_pixels, area_m2, n_properties, classification, cx, cy,
                       covered_m2 (so a scar spanning two months appears in
                       both months' files with the same values)
  scar_property_YYYY_MM  whole-scar x property overlaps (repeated likewise)
  scar_muni_YYYY_MM    PIECE x municipality intersection_area_m2, covered_m2
  scar_geom_YYYY_MM.gpkg piece polygons
  scar_pieces_YYYY_MM  piece n_pixels / area, scar first/last day, n_months
  car_properties_<UF>  as in 03
and out_dir/fire_escape_classification_monthly.csv (municipality-month, as 03).

Consequence to keep in mind downstream: scar COUNTS are per month, so a scar
burning in two months of one quarter is counted in both months (05 sums
monthly counts to quarters). Areas are not double counted.

Checkpoint: after every month, parts/state.pkl (carry, next scar id, unwritten
months' buffers, last month done) is written atomically, so a requeued job
resumes. parts/manifest.json must match on resume.

Usage:
  python 03c_classify_daily.py --W 4 --out_dir output/escape_national_daily_W4 \\
      --mcd64_dir data/mcd64a1 --car_dir data/car --muni_shp data/municipios_2022.gpkg \\
      --start 2012-01 --end 2024-12
"""

import argparse
import importlib.util
import json
import os
import pickle
import subprocess
import sys
import time
from collections import defaultdict
from datetime import date
from pathlib import Path

os.environ["ESCAPE_DETAIL"] = "1"   # 03's loaders/overlay fail loudly in detail mode
os.environ.pop("CAR_DROP_CANCELLED", None)  # keep all statuses, as the national run

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

here = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


ds = load("daily_scars", here / "03b_daily_scars.py")
c03 = ds.c03
MODIS_CRS = c03.MODIS_CRS
N_TILES = len(c03.TILE_STATE_MAP)  # 18 tiles every month
ALL_STATES = sorted({s for v in c03.TILE_STATE_MAP.values() for s in v})


def ym_next(y, m):
    return (y + (m == 12), m % 12 + 1)


def ym_of_day(d):
    dt = date.fromordinal(int(d))
    return (dt.year, dt.month)


def polygonal(g):
    """Polygonal part of a geometry (intersections can add lines/points)."""
    if g is None or g.is_empty:
        return None
    if g.geom_type in ("Polygon", "MultiPolygon"):
        return g
    parts = [p for p in shapely.get_parts(g) if p.geom_type in ("Polygon", "MultiPolygon") and not p.is_empty]
    if not parts:
        return None
    flat = [q for p in parts for q in shapely.get_parts(p)]
    return flat[0] if len(flat) == 1 else shapely.multipolygons(flat)


def atomic_pickle(obj, path):
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as f:
        pickle.dump(obj, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--W", type=int, required=True, help="max days between linked pixels")
    ap.add_argument("--mcd64_dir", default="data/mcd64a1")
    ap.add_argument("--car_dir", default="data/car")
    ap.add_argument("--muni_shp", default="data/municipios_2022.gpkg")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--start", default="2012-01")
    ap.add_argument("--end", default="2024-12")
    args = ap.parse_args()
    W = args.W
    assert W >= 0
    start = tuple(int(x) for x in args.start.split("-"))
    end = tuple(int(x) for x in args.end.split("-"))
    assert start <= end

    out = Path(args.out_dir)
    detail_dir = out / "detail"
    parts_dir = out / "parts"
    for d in (out, detail_dir, parts_dir):
        d.mkdir(parents=True, exist_ok=True)

    import numpy, scipy, rasterio
    print(f"=== 03c_classify_daily.py  W={W}  {args.start}..{args.end} ===")
    print(f"python {sys.version.split()[0]} numpy {numpy.__version__} scipy {scipy.__version__} "
          f"pandas {pd.__version__} geopandas {gpd.__version__} shapely {shapely.__version__} "
          f"rasterio {rasterio.__version__}")
    head = subprocess.run(["git", "-C", str(here), "rev-parse", "HEAD"],
                          capture_output=True, text=True).stdout.strip()
    print(f"git HEAD {head}")
    manifest = {"git_head": head, "W": W, "start": args.start, "end": args.end,
                "car_dir": str(Path(args.car_dir).resolve()),
                "mcd64_dir": str(Path(args.mcd64_dir).resolve()),
                "muni_shp": str(Path(args.muni_shp).resolve())}
    mfile = parts_dir / "manifest.json"
    if mfile.exists():
        prev = json.loads(mfile.read_text())
        if prev != manifest:
            raise RuntimeError(f"checkpoint manifest mismatch:\n{prev}\nvs\n{manifest}\nuse a fresh out_dir")
        print("resuming: manifest matches")
    else:
        mfile.write_text(json.dumps(manifest, indent=1))

    # ---- municipalities (as in 03) ----
    muni_gdf = gpd.read_file(args.muni_shp)
    for col in ["code_muni", "CD_MUN", "CD_GEOCMU", "cod_muni", "geocodigo"]:
        if col in muni_gdf.columns:
            if col != "code_muni":
                muni_gdf = muni_gdf.rename(columns={col: "code_muni"})
            break
    assert "code_muni" in muni_gdf.columns
    muni_modis = muni_gdf[["geometry", "code_muni"]].to_crs(MODIS_CRS)
    print(f"{len(muni_gdf)} municipalities")

    # ---- HDF files by month ----
    groups = defaultdict(list)
    for p in sorted(Path(args.mcd64_dir).rglob("*.hdf")):
        parsed = c03.parse_hdf_filename(p)
        if parsed is None:
            continue
        y, m, t = parsed
        if start <= (y, m) <= end:
            groups[(y, m)].append((p, t))
    months = []
    ym = start
    while ym <= end:
        months.append(ym)
        ym = ym_next(*ym)
    for ym in months:
        tiles = sorted(t for _, t in groups.get(ym, []))
        if len(tiles) != N_TILES or len(set(tiles)) != N_TILES or set(tiles) != set(c03.TILE_STATE_MAP):
            raise RuntimeError(f"{ym}: {len(tiles)} tiles {tiles}, expected the {N_TILES} of TILE_STATE_MAP")
    print(f"{len(months)} months, {N_TILES} tiles each")

    # ---- CAR, all states, once (every month uses all 18 tiles, so the
    # monthly path also loads all states) ----
    car_parts = []
    for state in ALL_STATES:
        g = c03.load_car_for_states(args.car_dir, [state])
        if g.empty:
            raise RuntimeError(f"no CAR for {state}")
        g = g.to_crs(MODIS_CRS)
        props = pd.DataFrame(g.drop(columns="geometry"))
        props["area_geom_m2"] = g.geometry.area.values
        props["is_valid"] = g.geometry.is_valid.values
        c03.atomic_to_csv(props, detail_dir / f"car_properties_{state}.csv.gz")
        finite = np.isfinite(g.geometry.area.values)
        if not finite.all():
            print(f"  {state}: dropping {(~finite).sum()} CAR polygons with non-finite area")
            g = g[finite]
        car_parts.append(g)
    car_combined = gpd.GeoDataFrame(pd.concat(car_parts, ignore_index=True),
                                    geometry="geometry", crs=MODIS_CRS)
    car_geom = car_combined[["geometry"]]
    print(f"CAR: {len(car_combined):,} properties, {len(ALL_STATES)} states")

    # ---- state / resume ----
    sfile = parts_dir / "state.pkl"
    if sfile.exists():
        with open(sfile, "rb") as f:
            st = pickle.load(f)
        print(f"resuming after {st['last']}: {len(st['carry']):,} open pixels, "
              f"{len(st['buffers'])} months buffered")
    else:
        st = {"last": None, "carry": ds.empty_carry(), "next_uid": 1,
              "buffers": {}, "written": []}

    def add_finished(fin):
        """Classify finished scars; buffer their pieces by calendar month."""
        if fin.empty:
            return
        scars, pieces = ds.scar_pieces(fin)
        classified = scars.rename(columns={"scar_uid": "scar_id"})
        classified, pairs = c03.classify_scars(classified, car_geom, return_pairs=True)
        scars_df, overlaps_df, covered_gdf = c03.scar_detail_tables(classified, car_combined, pairs)
        assert scars_df["scar_id"].is_unique
        whole = classified.set_index("scar_id")
        pc = pieces.rename(columns={"scar_uid": "scar_id", "n_pixels": "piece_n_pixels",
                                    "area_m2": "piece_area_m2"})
        for c in ("classification", "n_properties", "area_m2", "n_pixels", "first_day", "last_day", "n_months"):
            pc[c] = pc["scar_id"].map(whole[c]).values
        assert pc["classification"].notna().all()
        cov = covered_gdf.set_index("scar_id").geometry
        for (yr, mo), g in pc.groupby(["year", "month"], sort=True):
            key = (int(yr), int(mo))
            b = st["buffers"].setdefault(key, {"pieces": [], "covered": [], "scars": [], "overlaps": []})
            assert key not in st["written"], f"piece for {key} after its files were written"
            b["pieces"].append(g.copy())
            ids = g["scar_id"].to_numpy()
            b["scars"].append(scars_df[scars_df["scar_id"].isin(ids)].copy())
            b["overlaps"].append(overlaps_df[overlaps_df["scar_id"].isin(ids)].copy())
            have = [i for i in ids if i in cov.index]
            if have:
                pg = g.set_index("scar_id").geometry.loc[have].values
                cg = shapely.intersection(np.asarray(cov.loc[have].values, dtype=object),
                                          np.asarray(pg, dtype=object))
                cg = [polygonal(x) for x in cg]
                keep = [x is not None for x in cg]
                b["covered"].append(gpd.GeoDataFrame(
                    {"scar_id": np.array(have)[keep]},
                    geometry=[x for x in cg if x is not None], crs=MODIS_CRS))

    def write_month(key):
        yr, mo = key
        tag = f"{yr}_{mo:02d}"
        b = st["buffers"].pop(key, None)
        muni_agg = pd.DataFrame()
        if b is not None and b["pieces"]:
            P = gpd.GeoDataFrame(pd.concat(b["pieces"], ignore_index=True), geometry="geometry", crs=MODIS_CRS)
            assert P["scar_id"].is_unique, f"{tag}: scar with two pieces in one month"
            res = c03.aggregate_to_municipality(
                P[["geometry", "scar_id", "classification", "n_pixels", "area_m2", "n_properties"]],
                muni_gdf, return_overlay=True)
            if isinstance(res, tuple):
                muni_agg, scar_muni = res
            else:
                muni_agg, scar_muni = res, pd.DataFrame(columns=["scar_id", "code_muni", "intersection_area_m2"])
            covered = [c for c in b["covered"] if len(c)]
            if covered and not scar_muni.empty:
                C = gpd.GeoDataFrame(pd.concat(covered, ignore_index=True), geometry="geometry", crs=MODIS_CRS)
                cm = gpd.overlay(C, muni_modis, how="intersection")
                cm["covered_m2"] = cm.geometry.area
                cm = cm.groupby(["scar_id", "code_muni"], as_index=False)["covered_m2"].sum()
                scar_muni = scar_muni.merge(cm, on=["scar_id", "code_muni"], how="left")
            scar_muni["covered_m2"] = scar_muni["covered_m2"].fillna(0.0) if "covered_m2" in scar_muni else 0.0
            scars_df = pd.concat(b["scars"], ignore_index=True)
            overlaps_df = pd.concat(b["overlaps"], ignore_index=True)
            assert scars_df["scar_id"].is_unique and set(scars_df["scar_id"]) == set(P["scar_id"])
            pieces_tab = pd.DataFrame(P[["scar_id", "piece_n_pixels", "piece_area_m2", "n_pixels",
                                        "area_m2", "first_day", "last_day", "n_months"]])
            for name, df in (("scars", scars_df), ("scar_property", overlaps_df),
                             ("scar_muni", scar_muni), ("scar_pieces", pieces_tab)):
                df = df.copy()
                df["year"] = yr
                df["month"] = mo
                c03.atomic_to_csv(df, detail_dir / f"{name}_{tag}.csv.gz")
            gtmp = detail_dir / f"tmp_scar_geom_{tag}.gpkg"
            if gtmp.exists():
                gtmp.unlink()
            P[["scar_id", "piece_n_pixels", "geometry"]].to_file(gtmp, driver="GPKG", layer="scars")
            os.replace(gtmp, detail_dir / f"scar_geom_{tag}.gpkg")
        if not muni_agg.empty:
            muni_agg["year"] = yr
            muni_agg["month"] = mo
            muni_agg["n_failed_tiles"] = 0
            c03.atomic_to_csv(muni_agg, parts_dir / f"muni_{tag}.csv")
        st["written"].append(key)
        print(f"  wrote {tag}: {0 if b is None else sum(len(p) for p in b['pieces']):,} pieces, "
              f"{len(muni_agg)} municipalities")

    for i, key in enumerate(months):
        if st["last"] is not None and key <= st["last"]:
            continue
        t0 = time.time()
        yr, mo = key
        P = []
        for hdf, tile in sorted(groups[key], key=lambda x: x[1]):
            burn, _, _ = c03.read_mcd64a1_hdf(str(hdf))   # failure raises: no silent zeros
            P.append(ds.tile_pixels(burn, tile, yr, mo))
        P = pd.concat(P, ignore_index=True)
        fin, carry, next_uid = ds.step_month(st["carry"], st["next_uid"], yr, mo, P, W)
        is_last = i == len(months) - 1
        if is_last:
            rest, next_uid = ds.flush_carry(carry, next_uid, W)
            fin = pd.concat([fin, rest], ignore_index=True)
            carry = ds.empty_carry()
        st["carry"], st["next_uid"] = carry, next_uid
        add_finished(fin)
        # months that no open scar reaches back into are complete
        oldest_open = ym_of_day(carry["day"].min()) if len(carry) else ym_next(*key)
        for k in [k for k in months if k <= key and k not in st["written"] and k < oldest_open]:
            write_month(k)
        st["last"] = key
        atomic_pickle(st, sfile)
        print(f"[{i + 1}/{len(months)}] {yr}-{mo:02d}: {len(P):,} burned px, {len(fin):,} px in "
              f"{fin['scar_uid'].nunique() if len(fin) else 0:,} finished scars, {len(carry):,} px open "
              f"(oldest open month {oldest_open}), {time.time() - t0:.0f}s", flush=True)

    assert not st["buffers"], f"unwritten months: {list(st['buffers'])}"
    assert sorted(st["written"]) == months, "not every month written"
    parts = sorted(parts_dir.glob("muni_*.csv"))
    final = pd.concat([pd.read_csv(p) for p in parts], ignore_index=True)
    final["pct_escaped"] = np.where(final["area_total_km2"] > 0,
                                    final["area_escaped_km2"] / final["area_total_km2"], 0.0)
    final.to_csv(out / "fire_escape_classification_monthly.csv", index=False)
    print(f"Saved {len(final):,} municipality-month rows; done.")


if __name__ == "__main__":
    main()
