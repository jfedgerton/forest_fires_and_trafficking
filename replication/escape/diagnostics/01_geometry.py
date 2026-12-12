#!/usr/bin/env python3
"""
01_geometry.py: fast geometry diagnostics for the escape review (Roar job A).

Read-only with respect to the pipeline. Writes to diagnostics/output/:
  d1_car_states_on_disk.csv   D1 (C-104): which CAR state folders exist, files,
                              feature counts, CRS, status-like attribute columns
  d1_car_status_values.csv    value counts of status-like CAR columns (C-106)
  muni_geometry.csv           code_muni, uf, area_km2 (equal-area), centroid lon/lat
                              (for C-121 share-of-area, R6 P3 distance, Conley SEs)
  muni_adjacency.csv          queen-contiguity edge list, each pair once
                              (for D9 Moran's I and the C-116 neighbour model)

Usage:
  python 01_geometry.py --base /storage/work/jfe4/forest_fires_and_trafficking [--skip-d1]
"""

import argparse
import re
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

try:
    import pyogrio
except ImportError:
    pyogrio = None

# South America Albers Equal Area (ESRI:102033) for areas
ALBERS_SA = ("+proj=aea +lat_1=-5 +lat_2=-42 +lat_0=-32 +lon_0=-60 "
             "+x_0=0 +y_0=0 +ellps=aust_SA +units=m +no_defs")

ALL_27_UF = ["RO", "AC", "AM", "RR", "PA", "AP", "TO", "MA", "PI", "CE", "RN", "PB",
             "PE", "AL", "SE", "BA", "MG", "ES", "RJ", "SP", "PR", "SC", "RS", "MS",
             "MT", "GO", "DF"]
UF_CODE = {"RO": 11, "AC": 12, "AM": 13, "RR": 14, "PA": 15, "AP": 16, "TO": 17,
           "MA": 21, "PI": 22, "CE": 23, "RN": 24, "PB": 25, "PE": 26, "AL": 27,
           "SE": 28, "BA": 29, "MG": 31, "ES": 32, "RJ": 33, "SP": 35, "PR": 41,
           "SC": 42, "RS": 43, "MS": 50, "MT": 51, "GO": 52, "DF": 53}
CODE_UF = {v: k for k, v in UF_CODE.items()}
STATUS_RE = re.compile(r"(status|situac|condic|tipo|ind_)", re.IGNORECASE)


def find_muni_file(data_dir):
    gpkgs = sorted(data_dir.glob("municipios_*.gpkg"))
    if gpkgs:
        return gpkgs[0]
    shps = sorted(data_dir.glob("municipios_*/*.shp"))
    if shps:
        return shps[0]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="/storage/work/jfe4/forest_fires_and_trafficking")
    ap.add_argument("--skip-d1", action="store_true",
                    help="skip D1 (reads every CAR file; slow); build only municipality geometry and adjacency")
    args = ap.parse_args()

    base = Path(args.base)
    data_dir = base / "code/escape_classification/data"
    car_dir = data_dir / "car"
    out_dir = base / "replication/escape/diagnostics/output"
    out_dir.mkdir(parents=True, exist_ok=True)

    with open(out_dir / "versions_python_geometry.txt", "w") as f:
        f.write(f"python {sys.version}\n")
        f.write(f"geopandas {gpd.__version__}\npandas {pd.__version__}\nnumpy {np.__version__}\n")
        f.write(f"pyogrio {getattr(pyogrio, '__version__', 'missing')}\n")

    # ------------------------------------------------------------------
    # D1: CAR folders on disk (C-104), status-like columns (C-106)
    # ------------------------------------------------------------------
    d1 = None
    n_with = None
    if args.skip_d1:
        print("--- D1: skipped (--skip-d1) ---")
    else:
        print("--- D1: CAR states on disk ---")
        rows = []
        status_rows = []
        for uf in ALL_27_UF:
            sdir = car_dir / uf
            files = []
            if sdir.exists():
                files = (sorted(sdir.rglob("*.gpkg")) + sorted(sdir.rglob("*.shp"))
                         + sorted(sdir.rglob("*.zip")))
            n_features = 0
            crs = ""
            status_cols = []
            read_errors = 0
            for fp in files:
                path = f"zip://{fp}" if fp.suffix == ".zip" else str(fp)
                try:
                    if pyogrio is not None:
                        info = pyogrio.read_info(path)
                        n_features += int(info["features"])
                        crs = crs or str(info["crs"])
                        cols = list(info["fields"])
                    else:
                        g = gpd.read_file(path, rows=1)
                        cols = list(g.columns)
                        crs = crs or str(g.crs)
                        n_features = -1   # unknown without pyogrio
                    sc = [c for c in cols if STATUS_RE.search(c)]
                    status_cols.extend(sc)
                    if sc and pyogrio is not None:
                        attrs = pyogrio.read_dataframe(path, columns=sc, read_geometry=False)
                        for c in sc:
                            vc = attrs[c].astype(str).value_counts(dropna=False)
                            for val, cnt in vc.items():
                                status_rows.append({"uf": uf, "file": fp.name, "column": c,
                                                    "value": val, "count": int(cnt)})
                except Exception as e:
                    read_errors += 1
                    print(f"  {uf} {fp.name}: read error {e}")
            rows.append({"uf": uf, "folder_exists": sdir.exists(), "n_files": len(files),
                         "n_features": n_features, "crs": crs, "read_errors": read_errors,
                         "status_like_columns": ";".join(sorted(set(status_cols)))})
            print(f"  {uf}: folder={sdir.exists()} files={len(files)} features={n_features}")
        d1 = pd.DataFrame(rows)
        d1.to_csv(out_dir / "d1_car_states_on_disk.csv", index=False)
        pd.DataFrame(status_rows).to_csv(out_dir / "d1_car_status_values.csv", index=False)
        n_with = int((d1["n_files"] > 0).sum())
        print(f"  States with CAR files: {n_with} of 27")

    # ------------------------------------------------------------------
    # Municipality geometry: area, centroid, queen adjacency
    # ------------------------------------------------------------------
    print("--- Municipality geometry ---")
    muni_file = find_muni_file(data_dir)
    assert muni_file is not None, f"No municipios_* file under {data_dir}"
    muni = gpd.read_file(muni_file)
    code_col = next(c for c in ["code_muni", "CD_MUN", "CD_GEOCMU", "cod_muni", "geocodigo"]
                    if c in muni.columns)
    muni = muni.rename(columns={code_col: "code_muni"})[["code_muni", "geometry"]]
    muni["code_muni"] = pd.to_numeric(muni["code_muni"]).astype("int64")
    assert muni["code_muni"].is_unique, "duplicate municipality codes in boundary file"
    muni["geometry"] = muni.geometry.make_valid()

    muni_ea = muni.to_crs(ALBERS_SA)
    cent = muni_ea.geometry.centroid.to_crs("EPSG:4326")
    geo = pd.DataFrame({
        "code_muni": muni["code_muni"].values,
        "uf_code": (muni["code_muni"] // 100000).astype(int).values,
        "area_km2": (muni_ea.geometry.area / 1e6).values,
        "centroid_lon": cent.x.values,
        "centroid_lat": cent.y.values,
    })
    geo["uf"] = geo["uf_code"].map(CODE_UF)
    assert geo["uf"].notna().all(), "municipality codes with unknown UF prefix"
    assert (geo["area_km2"] > 0).all()
    geo.to_csv(out_dir / "muni_geometry.csv", index=False)
    print(f"  {len(geo)} municipalities; total area {geo['area_km2'].sum():,.0f} km2")

    # Queen contiguity: polygons that share any boundary point
    left = muni_ea[["code_muni", "geometry"]]
    pairs = gpd.sjoin(left, left, how="inner", predicate="intersects")
    pairs = pairs[pairs["code_muni_left"] < pairs["code_muni_right"]]
    adj = (pairs[["code_muni_left", "code_muni_right"]]
           .rename(columns={"code_muni_left": "code_muni_a", "code_muni_right": "code_muni_b"})
           .drop_duplicates()
           .sort_values(["code_muni_a", "code_muni_b"]))
    adj.to_csv(out_dir / "muni_adjacency.csv", index=False)
    deg = pd.concat([adj["code_muni_a"], adj["code_muni_b"]]).value_counts()
    n_isolated = len(set(geo["code_muni"]) - set(deg.index))
    print(f"  {len(adj)} adjacency pairs; median degree {deg.median():.0f}; isolated {n_isolated}")

    with open(out_dir / "summary_geometry.md", "w") as f:
        f.write("## D1 CAR on disk (C-104, C-106)\n")
        if d1 is None:
            f.write("- Skipped (--skip-d1)\n\n")
        else:
            f.write(f"- States with CAR files: {n_with} of 27\n")
            f.write(f"- Missing: {', '.join(d1.loc[d1['n_files'] == 0, 'uf'])}\n")
            f.write(f"- States with read errors: {', '.join(d1.loc[d1['read_errors'] > 0, 'uf']) or 'none'}\n")
            f.write(f"- Status-like CAR columns found: {', '.join(sorted(set(';'.join(d1['status_like_columns']).split(';')) - {''})) or 'none'}\n\n")
        f.write("## Municipality geometry\n")
        f.write(f"- {len(geo)} municipalities; {len(adj)} queen pairs; isolated {n_isolated}\n")
    print("Done.")


if __name__ == "__main__":
    main()
