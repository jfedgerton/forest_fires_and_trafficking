#!/usr/bin/env python3
"""
Synthetic tests for 01_geometry.py, 02_car_coverage.py and the metric functions
of 03_scar_diagnostics.py. Known answers are built into the geometry.

Usage: python test_python_diagnostics.py <scratch_base_dir>
"""
import importlib.util
import subprocess
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import box

HERE = Path(__file__).resolve().parent.parent
base = Path(sys.argv[1])
data = base / "code/escape_classification/data"
(data / "car/PA").mkdir(parents=True, exist_ok=True)
out = base / "replication/escape/diagnostics/output"
n_pass = 0


def chk(cond, msg):
    global n_pass
    if not cond:
        raise SystemExit(f"FAIL: {msg}")
    print(f"PASS: {msg}")
    n_pass += 1


# ---------------- synthetic municipalities (EPSG:4326, near the equator) -------------
# 2x2 PA municipalities (codes 15xxxxx) and 2 BA municipalities (29xxxxx) in a row.
cells = [(0, 0, 1500010), (1, 0, 1500020), (0, 1, 1500030), (1, 1, 1500040),
         (2, 0, 2900010), (3, 0, 2900020)]
muni = gpd.GeoDataFrame({"code_muni": [float(c) for *_, c in cells]},
                        geometry=[box(-50 + x * 0.1, -5 + y * 0.1, -50 + (x + 1) * 0.1, -5 + (y + 1) * 0.1)
                                  for x, y, _ in cells], crs="EPSG:4326")
muni.to_file(data / "municipios_2022.gpkg", driver="GPKG")

# CAR in PA: covers the left half of muni 1500010 exactly once, plus a duplicate
# polygon over the same area (overlap ratio 2 for that area), nothing in BA.
car = gpd.GeoDataFrame({"cod_imovel": ["A", "A2"], "ind_status": ["AT", "PE"]},
                       geometry=[box(-50, -5, -49.95, -4.9), box(-50, -5, -49.95, -4.9)],
                       crs="EPSG:4326")
car.to_file(data / "car/PA/car_PA.gpkg", driver="GPKG")

py = sys.executable
subprocess.run([py, "-I", str(HERE / "01_geometry.py"), "--base", str(base)], check=True)
subprocess.run([py, "-I", str(HERE / "02_car_coverage.py"), "--base", str(base), "--res", "100"], check=True)

d1 = pd.read_csv(out / "d1_car_states_on_disk.csv")
chk(int(d1.loc[d1.uf == "PA", "n_features"].iloc[0]) == 2, "D1 counts 2 CAR features in PA")
chk((d1["n_files"] > 0).sum() == 1, "D1 finds CAR for exactly 1 state")
chk("ind_status" in d1.loc[d1.uf == "PA", "status_like_columns"].iloc[0], "D1 finds status column")
geo = pd.read_csv(out / "muni_geometry.csv")
chk(len(geo) == 6 and set(geo.uf) == {"PA", "BA"}, "6 municipalities with UF")
a = geo.area_km2.values
chk(a.max() / a.min() < 1.01 and 115 < a.mean() < 130, "areas ~123 km2 each (0.1 deg at equator)")
adj = pd.read_csv(out / "muni_adjacency.csv")
# queen pairs: within 2x2 block 6 pairs; 1500020-2900010 (shared edge); 1500040-2900010 (corner); 2900010-2900020
chk(len(adj) == 9, f"queen adjacency has 9 pairs (got {len(adj)})")
cov = pd.read_csv(out / "car_coverage_by_muni.csv").set_index("code_muni")
chk(abs(cov.loc[1500010, "car_cov_share"] - 0.5) < 0.02, "muni 1500010 coverage ~0.5")
chk(cov.loc[1500020, "car_cov_share"] == 0, "muni 1500020 coverage 0")
chk(cov.loc[2900010, "car_cov_share"] != cov.loc[2900010, "car_cov_share"], "BA coverage is NA, not 0")
st = pd.read_csv(out / "car_coverage_state_summary.csv").set_index("uf")
chk(abs(st.loc["PA", "overlap_ratio"] - 2.0) < 0.05, "PA overlap ratio ~2 (duplicate claim)")

# ---------------- 03 metric functions on hand-built scars (projected metres) ---------
spec = importlib.util.spec_from_file_location("scar", HERE / "03_scar_diagnostics.py")
sd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sd)
P = 463.31271653
crs = sd.MODIS_CRS
carm = gpd.GeoDataFrame({"car_idx": [0, 1, 2, 3, 4]}, geometry=[
    box(0, 0, 10 * P, 10 * P),            # 0: property A
    box(0, 0, 10 * P, 10 * P),            # 1: exact duplicate of A
    box(20 * P, 0, 30 * P, 10 * P),       # 2: property B
    box(30 * P, 0, 40 * P, 10 * P),       # 3: property C, adjacent to B
    box(50 * P, 0, 60 * P, 10 * P),       # 4: property D
], crs=crs)
scars = gpd.GeoDataFrame({
    "scar_id": [1, 2, 3, 4],
    "n_pixels": [4, 20, 1, 50],
    "area_m2": [4 * P * P, 20 * P * P, P * P, 50 * P * P]}, geometry=[
    box(2 * P, 2 * P, 4 * P, 4 * P),          # 1: inside A (and duplicate) -> escaped by overlap only
    box(25 * P, 0, 35 * P, 2 * P),            # 2: half in B, half in C -> genuinely escaped
    box(29.99 * P, 5 * P, 30.99 * P, 6 * P),  # 3: one pixel, sliver in B -> escaped by sliver
    box(55 * P, 0, 65 * P, 5 * P),            # 4: half inside D, half outside -> contained, 50% outside
], crs=crs)
pairs = sd.match_scars_to_car(scars, carm)
cls = sd.classify_from_pairs(scars, pairs).set_index("scar_id")
chk(list(cls.loc[[1, 2, 3, 4], "classification"]) == ["escaped", "escaped", "escaped", "contained"],
    "classification matches the classifier rule (count of intersecting polygons)")
esc = sd.escaped_metrics(cls.reset_index(), pairs, carm).set_index("scar_id")
chk(esc.loc[1, "overlap_driven"] == 1 and esc.loc[1, "n_exact_duplicates"] == 1, "scar 1 flagged overlap-driven (duplicate claim)")
chk(esc.loc[2, "overlap_driven"] == 0 and esc.loc[2, "esc_rel_25"] == 1, "scar 2 genuine escape survives 25% rule")
chk(esc.loc[3, "single_pixel"] and esc.loc[3, "esc_rel_10"] == 0 and esc.loc[3, "esc_abs_0.5px"] == 0,
    "scar 3 single-pixel sliver drops under min-overlap rules")
con = sd.contained_metrics(cls.reset_index(), pairs).set_index("scar_id")
chk(abs(con.loc[4, "outside_share"] - 0.5) < 1e-9, "contained scar 4 has 50% outside its polygon")
prev = gpd.GeoDataFrame({"scar_id": [9], "area_m2": [P * P]}, geometry=[box(65 * P, 0, 66 * P, 1 * P)], crs=crs)
share, n = sd.cross_month_touch(scars, prev)
chk(n == 1 and abs(share - 50 / 75) < 1e-9, "D8 touch share = scar 4 area / total (50/75)")
summ = sd.summarise_escaped(esc.reset_index())
chk(abs(summ["area_surviving_esc_rel_25"] - 24 / 25) < 1e-9, "area surviving 25% rule = 24/25 (duplicate claim passes min-overlap; caught by overlap rule instead)")
print(f"\nAll {n_pass} Python checks passed.")
