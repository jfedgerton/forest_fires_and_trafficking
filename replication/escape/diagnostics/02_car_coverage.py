#!/usr/bin/env python3
"""
02_car_coverage.py: municipal CAR coverage share (Roar job B, part 1).

For each state with CAR files, rasterises municipalities and CAR polygons on a
common equal-area grid and computes, per municipality:
  car_cov_share  share of municipal area covered by at least one CAR polygon
                 (overlapping claims counted once; fixed in time, NOT fire-based)
Also per state:
  overlap_ratio  sum of CAR polygon areas / area covered by any CAR polygon
                 (1 = no overlap; >1 = overlapping self-declared claims, C-106)

States with no CAR folder get car_cov_share = NA (not 0) and car_on_disk = False.
Used by the approved C-117 fix (02_robustness.R reads car_coverage_by_muni.csv).

Checkpointed per state (car_coverage_<UF>.csv). Re-running skips finished states.

Usage:
  python 02_car_coverage.py --base /storage/work/jfe4/forest_fires_and_trafficking [--res 250]
"""

import argparse
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from rasterio.features import rasterize
from rasterio.transform import from_origin

ALBERS_SA = ("+proj=aea +lat_1=-5 +lat_2=-42 +lat_0=-32 +lon_0=-60 "
             "+x_0=0 +y_0=0 +ellps=aust_SA +units=m +no_defs")
UF_CODE = {"RO": 11, "AC": 12, "AM": 13, "RR": 14, "PA": 15, "AP": 16, "TO": 17,
           "MA": 21, "PI": 22, "CE": 23, "RN": 24, "PB": 25, "PE": 26, "AL": 27,
           "SE": 28, "BA": 29, "MG": 31, "ES": 32, "RJ": 33, "SP": 35, "PR": 41,
           "SC": 42, "RS": 43, "MS": 50, "MT": 51, "GO": 52, "DF": 53}


def load_car_state(state_dir):
    """Same file priority as 03_classify_fires.load_car_for_states: gpkg, then shp, then zip."""
    gpkgs = sorted(state_dir.rglob("*.gpkg"))
    shps = sorted(state_dir.rglob("*.shp"))
    zips = sorted(state_dir.rglob("*.zip"))
    parts = []
    for group, prefix in [(gpkgs, ""), (shps, ""), (zips, "zip://")]:
        for fp in group:
            try:
                g = gpd.read_file(f"{prefix}{fp}", columns=[])
                parts.append(g[["geometry"]])
            except Exception as e:
                print(f"    read error {fp.name}: {e}")
        if parts:
            break
    if not parts:
        return None
    crs = parts[0].crs
    out = gpd.GeoDataFrame(pd.concat([p.to_crs(crs) for p in parts], ignore_index=True),
                           geometry="geometry", crs=crs)
    out = out[out.geometry.notna() & ~out.geometry.is_empty]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="/storage/work/jfe4/forest_fires_and_trafficking")
    ap.add_argument("--res", type=float, default=250.0, help="grid cell size in metres")
    args = ap.parse_args()

    base = Path(args.base)
    data_dir = base / "code/escape_classification/data"
    car_dir = data_dir / "car"
    out_dir = base / "replication/escape/diagnostics/output"
    ck_dir = out_dir / "car_coverage_by_state"
    ck_dir.mkdir(parents=True, exist_ok=True)

    muni_file = sorted(data_dir.glob("municipios_*.gpkg")) or sorted(data_dir.glob("municipios_*/*.shp"))
    assert muni_file, f"No municipios_* file under {data_dir}"
    muni = gpd.read_file(muni_file[0])
    code_col = next(c for c in ["code_muni", "CD_MUN", "CD_GEOCMU", "cod_muni", "geocodigo"]
                    if c in muni.columns)
    muni = muni.rename(columns={code_col: "code_muni"})[["code_muni", "geometry"]]
    muni["code_muni"] = pd.to_numeric(muni["code_muni"]).astype("int64")
    muni["geometry"] = muni.geometry.make_valid()
    muni = muni.to_crs(ALBERS_SA)
    muni["uf_code"] = (muni["code_muni"] // 100000).astype(int)

    state_rows = []
    for uf, code in UF_CODE.items():
        ck = ck_dir / f"car_coverage_{uf}.csv"
        m_s = muni[muni["uf_code"] == code].reset_index(drop=True)
        if len(m_s) == 0:
            print(f"{uf}: no municipalities in boundary file, skipped")
            continue
        if ck.exists():
            print(f"{uf}: checkpoint exists, skipping")
            continue

        sdir = car_dir / uf
        car = load_car_state(sdir) if sdir.exists() else None
        if car is None or len(car) == 0:
            pd.DataFrame({"code_muni": m_s["code_muni"], "uf": uf, "car_on_disk": False,
                          "car_cov_share": np.nan, "n_cells": np.nan}).to_csv(ck, index=False)
            state_rows.append({"uf": uf, "car_on_disk": False, "n_car_polygons": 0,
                               "overlap_ratio": np.nan, "state_cov_share": np.nan})
            print(f"{uf}: no CAR on disk -> NA coverage")
            continue

        car = car.to_crs(ALBERS_SA)
        car["geometry"] = car.geometry.make_valid()
        minx, miny, maxx, maxy = m_s.total_bounds
        res = args.res
        width = int(np.ceil((maxx - minx) / res))
        height = int(np.ceil((maxy - miny) / res))
        transform = from_origin(minx, maxy, res, res)
        print(f"{uf}: {len(car):,} CAR polygons; grid {width} x {height}")

        muni_r = rasterize(((g, i + 1) for i, g in enumerate(m_s.geometry)),
                           out_shape=(height, width), transform=transform,
                           fill=0, dtype="int32")
        car_r = rasterize(((g, 1) for g in car.geometry), out_shape=(height, width),
                          transform=transform, fill=0, dtype="uint8")

        k = len(m_s)
        n_cells = np.bincount(muni_r.ravel(), minlength=k + 1)
        n_car = np.bincount(muni_r.ravel(), weights=car_r.ravel().astype(np.float64), minlength=k + 1)
        share = np.where(n_cells[1:] > 0, n_car[1:] / np.maximum(n_cells[1:], 1), np.nan)
        assert np.nanmax(share) <= 1.0 + 1e-9

        pd.DataFrame({"code_muni": m_s["code_muni"], "uf": uf, "car_on_disk": True,
                      "car_cov_share": share, "n_cells": n_cells[1:]}).to_csv(ck, index=False)

        covered_m2 = float(car_r.sum()) * res * res
        overlap_ratio = float(car.geometry.area.sum()) / covered_m2 if covered_m2 > 0 else np.nan
        state_rows.append({"uf": uf, "car_on_disk": True, "n_car_polygons": len(car),
                           "overlap_ratio": overlap_ratio,
                           "state_cov_share": float(car_r[muni_r > 0].mean())})
        print(f"  coverage median {np.nanmedian(share):.3f}; overlap ratio {overlap_ratio:.2f}")
        del muni_r, car_r, car

    # Combine all state checkpoints (including ones from earlier runs)
    parts = [pd.read_csv(f) for f in sorted(ck_dir.glob("car_coverage_*.csv"))]
    cov = pd.concat(parts, ignore_index=True)
    assert cov["code_muni"].is_unique, "municipality appears in two state checkpoints"
    cov.to_csv(out_dir / "car_coverage_by_muni.csv", index=False)
    if state_rows:
        st = pd.DataFrame(state_rows)
        prev = out_dir / "car_coverage_state_summary.csv"
        if prev.exists():
            st = pd.concat([pd.read_csv(prev), st]).drop_duplicates("uf", keep="last")
        st.to_csv(prev, index=False)
    print(f"Wrote car_coverage_by_muni.csv ({len(cov)} municipalities, "
          f"{int(cov['car_on_disk'].sum())} with CAR)")


if __name__ == "__main__":
    main()
