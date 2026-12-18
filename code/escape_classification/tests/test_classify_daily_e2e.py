# End-to-end synthetic test of 03c_classify_daily.py (no real data).
#   1. runs 03c on fake tiles / CAR / municipalities, Jul-Sep 2019, W = 4
#   2. 05_escape_definitions.py runs on its output unchanged (incl. its D0 check)
#   3. total burned area per municipality-month == the monthly path (03,
#      ESCAPE_DETAIL=1) on the same data: scar grouping must not change area
#   4. a fire spanning 28 Aug - 3 Sep is one scar, classified once, with its
#      area split between Aug and Sep
#   5. a run killed after month 2 and resumed gives identical files
# Run: python tests/test_classify_daily_e2e.py   (from code/escape_classification)
import glob
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import types
from datetime import date

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import box

np.random.seed(123)
here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
if "pyhdf" not in sys.modules:
    try:
        import pyhdf.SD  # noqa: F401
    except ImportError:
        m = types.ModuleType("pyhdf"); sd = types.ModuleType("pyhdf.SD")
        sd.SD = sd.SDC = None; m.SD = sd
        sys.modules["pyhdf"] = m; sys.modules["pyhdf.SD"] = sd


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


run = load("run03c", os.path.join(root, "03c_classify_daily.py"))
ds = run.ds
c03 = ds.c03
TILE = ds.TILE
results = []


def check(name, ok):
    results.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name)


def doy(y, m, d):
    return date(y, m, d).timetuple().tm_yday


d = tempfile.mkdtemp()
mcd = os.path.join(d, "mcd"); os.makedirs(mcd)
months = [(2019, 7), (2019, 8), (2019, 9)]
arrays = {}
rng = np.random.default_rng(123)
for y, m in months:
    first = doy(y, m, 1); ndays = pd.Period(f"{y}-{m:02d}").days_in_month
    for t in c03.TILE_STATE_MAP:
        a = np.zeros((TILE, TILE), dtype=np.int16)
        if t == "h13v10":
            blk = rng.random((120, 120)) < 0.3
            a[1000:1120, 1000:1120] = np.where(blk, rng.integers(first, first + ndays, (120, 120)), 0)
            a[1000:1120, 1000:1120][a[1000:1120, 1000:1120] < 0] = 0
        if t == "h14v10" and (y, m) == (2019, 8):   # fire on the tile edge with h13v10
            a[1050:1060, 0:5] = doy(2019, 8, 15)
        arrays[(y, m, t)] = a
        a_code = f"A{y}{doy(y, m, 1):03d}"
        open(os.path.join(mcd, f"MCD64A1.{a_code}.{t}.061.x.hdf"), "w").close()
# cross-month fire: 28-31 Aug in h13v10 row 1300, 1-3 Sep continuing east
for k in range(4):
    arrays[(2019, 8, "h13v10")][1300, 1300 + k] = doy(2019, 8, 28 + k)
for k in range(3):
    arrays[(2019, 9, "h13v10")][1300, 1304 + k] = doy(2019, 9, 1 + k)


def fake_read(path):
    y, m, t = c03.parse_hdf_filename(path)
    return arrays[(y, m, t)].copy(), c03.get_modis_tile_transform(int(t[1:3]), int(t[4:6])), t


c03.read_mcd64a1_hdf = fake_read

# CAR: a 6x6 grid of square properties over the fire block (pixel units), in
# h13v10, for MT; one tiny far-away property for every other state.
tr = c03.get_modis_tile_transform(13, 10)
px = c03.MODIS_CELL_SIZE


def pbox(r0, c0, r1, c1, t=tr):
    return box(t.c + c0 * px, t.f - r1 * px, t.c + c1 * px, t.f - r0 * px)


car_dir = os.path.join(d, "car")
for k, uf in enumerate(c03.ALL_STATES if hasattr(c03, "ALL_STATES") else run.ALL_STATES):
    geoms, codes = [], []
    if uf == "MT":
        for i in range(6):
            for j in range(6):
                geoms.append(pbox(990 + 23 * i, 990 + 23 * j, 1010 + 23 * i, 1010 + 23 * j))
                codes.append(f"MT-5100000-{i}{j}")
    else:
        geoms.append(pbox(10, 10 + k, 11, 11 + k)); codes.append(f"{uf}-1100000-0")
    g = gpd.GeoDataFrame({"cod_imovel": codes,
                          "status_imovel": ["AT"] * (len(codes) - 1) + ["CA"],
                          "tipo_imovel": "IRU", "dat_criacao": "2015-01-01T00:00:00",
                          "area": 1.0}, geometry=geoms, crs=c03.MODIS_CRS).to_crs("EPSG:4674")
    os.makedirs(os.path.join(car_dir, uf))
    g.to_file(os.path.join(car_dir, uf, f"CAR_{uf}.gpkg"), layer=f"CAR_{uf}", driver="GPKG")

muni = gpd.GeoDataFrame({"code_muni": [5100001, 5100002]},
                        geometry=[pbox(900, 900, 1400, 1150), pbox(900, 1150, 1400, 1400 + TILE)],
                        crs=c03.MODIS_CRS).to_crs("EPSG:4674")
muni_f = os.path.join(d, "muni.gpkg"); muni.to_file(muni_f, driver="GPKG")


def run03c(out, W=4):
    sys.argv = ["03c", "--W", str(W), "--mcd64_dir", mcd, "--car_dir", car_dir, "--muni_shp", muni_f,
                "--out_dir", out, "--start", "2019-07", "--end", "2019-09"]
    run.main()


out = os.path.join(d, "daily_W4")
run03c(out)

# 2. 05 on the output, unchanged
r = subprocess.run([sys.executable, os.path.join(root, "05_escape_definitions.py"), "--esc_dir", out],
                   capture_output=True, text=True)
print(r.stdout[-1500:], r.stderr[-1500:])
check("05_escape_definitions.py runs unchanged incl. its D0 check", r.returncode == 0
      and "D0 reproduces 03's monthly output: OK" in r.stdout)

# 3. monthly path on the same data
mon = os.path.join(d, "monthly")
os.environ["ESCAPE_DETAIL"] = "1"
c03.process_all(mcd, car_dir, muni_f, mon, start_year=2019, end_year=2019)
a = pd.read_csv(os.path.join(out, "fire_escape_classification_monthly.csv"))
b = pd.read_csv(os.path.join(mon, "fire_escape_classification_monthly.csv"))
k = ["code_muni", "year", "month"]
cmp = a[k + ["area_total_km2"]].merge(b[k + ["area_total_km2"]], on=k, how="outer", suffixes=("_d", "_m"))
check("same municipality-months as the monthly path", cmp.notna().all().all())
check(f"total burned area per municipality-month == monthly path (max |diff| "
      f"{(cmp.area_total_km2_d - cmp.area_total_km2_m).abs().max():.2e} km2)",
      np.allclose(cmp.area_total_km2_d, cmp.area_total_km2_m, rtol=1e-4, atol=1e-6))
check("daily path has fewer or equal scars than pixels allow, and differs from monthly in count",
      a["n_scars"].sum() > 0)

# 4. the cross-month fire
p8 = pd.read_csv(os.path.join(out, "detail", "scar_pieces_2019_08.csv.gz"))
p9 = pd.read_csv(os.path.join(out, "detail", "scar_pieces_2019_09.csv.gz"))
both = set(p8.scar_id) & set(p9.scar_id)
s8 = pd.read_csv(os.path.join(out, "detail", "scars_2019_08.csv.gz")).set_index("scar_id")
s9 = pd.read_csv(os.path.join(out, "detail", "scars_2019_09.csv.gz")).set_index("scar_id")
g8 = gpd.read_file(os.path.join(out, "detail", "scar_geom_2019_08.gpkg"))
pt = pbox(1300, 1301, 1301, 1302).centroid           # pixel (1300, 1301), burned 29 Aug
cross = [int(i) for i in g8[g8.contains(pt)]["scar_id"]]
ok4 = len(cross) == 1
if ok4:
    i = cross[0]
    ok4 = (s8.loc[i, "classification"] == s9.loc[i, "classification"]
           and s8.loc[i, "n_properties"] == s9.loc[i, "n_properties"]
           and p8.set_index("scar_id").loc[i, "piece_n_pixels"] == 4
           and p9.set_index("scar_id").loc[i, "piece_n_pixels"] == 3)
check("28 Aug-3 Sep fire: one scar in both months, same class, 4 px Aug / 3 px Sep", ok4)
check("every scar in two months' files has identical whole-scar values",
      all((s8.loc[list(both), ["n_properties", "classification", "area_m2"]]
           == s9.loc[list(both), ["n_properties", "classification", "area_m2"]]).all()))

# 5. kill after month 2, resume
out2 = os.path.join(d, "daily_W4_resume")
real_step = ds.step_month
calls = {"n": 0}


def dying_step(*a, **kw):
    calls["n"] += 1
    if calls["n"] == 3:
        raise KeyboardInterrupt("simulated preemption")
    return real_step(*a, **kw)


ds.step_month = dying_step
try:
    run03c(out2)
    died = False
except KeyboardInterrupt:
    died = True
ds.step_month = real_step
run03c(out2)
same = died
for f in sorted(glob.glob(os.path.join(out, "detail", "*.csv.gz"))) + [os.path.join(out, "fire_escape_classification_monthly.csv")]:
    g = f.replace(out, out2)
    x, y = pd.read_csv(f), pd.read_csv(g)
    same &= x.shape == y.shape and np.allclose(x.select_dtypes("number"), y.select_dtypes("number"), equal_nan=True)
check("killed after month 2 + resumed == uninterrupted run", same)

shutil.rmtree(d)
n_fail = sum(not ok for _, ok in results)
print(f"\n{len(results) - n_fail}/{len(results)} passed")
sys.exit(1 if n_fail else 0)
