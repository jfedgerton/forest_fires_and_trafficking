# Synthetic end-to-end test of ESCAPE_DETAIL in 03_classify_fires.py.
# 1. new code, default mode == old code (1430c42) monthly output
# 2. new code, detail mode == default mode monthly output
# 3. detail tables are internally consistent (overlaps, union coverage)
# 4. checkpoint resume reproduces the same output
import os, sys, shutil, tempfile, importlib.util
import numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import box

np.random.seed(123)
here = os.path.dirname(os.path.abspath(__file__))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


old = load("old03", sys.argv[1])  # e.g. git show 1430c42:code/escape_classification/03_classify_fires.py > old_03.py
new = load("new03", sys.argv[2])  # current 03_classify_fires.py

d = tempfile.mkdtemp()
mcd = os.path.join(d, "mcd"); os.makedirs(mcd)
# two months, one tile
for doy in ("245", "275"):
    open(os.path.join(mcd, f"MCD64A1.A2016{doy}.h13v10.061.x.hdf"), "w").close()

transform = new.get_modis_tile_transform(13, 10)
px = new.MODIS_CELL_SIZE
x0, y0 = transform.c, transform.f


def fake_reader(path):
    arr = np.zeros((60, 60), dtype=np.int16)
    if "A2016245" in path:
        arr[5:9, 5:9] = 250       # scar 1: 4x4 px
        arr[20:22, 20:22] = 250   # scar 2: 2x2 px
        arr[40, 40] = 250         # scar 3: 1 px, no CAR -> uncovered
    else:
        arr[5:7, 30:34] = 280     # scar 4
        arr[50:53, 10:12] = 280   # scar 5
    return arr, transform, "h13v10"


def cell(r, c):  # pixel (row, col) -> box in MODIS sinusoidal
    return box(x0 + c * px, y0 - (r + 1) * px, x0 + (c + 1) * px, y0 - r * px)


def rect(r0, r1, c0, c1):
    return box(x0 + c0 * px, y0 - r1 * px, x0 + c1 * px, y0 - r0 * px)


# CAR: state AA (WFS style) and BB (portal style), incl. a duplicate overlap
aa = [rect(4, 7, 4, 7), rect(7, 10, 4, 10), rect(4, 7, 4, 7),  # dup of #0
      rect(4, 8, 29, 32), rect(4, 8, 32, 36)]
bb = [rect(19, 23, 19, 23), rect(49, 54, 9, 13)]
car = os.path.join(d, "car")
for st, geoms, scol, lay in (("AA", aa, "status_imovel", "CAR_AA"),
                             ("BB", bb, "ind_status", "AREA_IMOVEL")):
    os.makedirs(os.path.join(car, st))
    g = gpd.GeoDataFrame({"cod_imovel": [f"{st}-{i}" for i in range(len(geoms))],
                          scol: ["AT"] * (len(geoms) - 1) + ["CA"],
                          "dat_criacao" if st == "AA" else "dat_criaca":
                              ["2015-01-01"] * len(geoms)},
                         geometry=geoms, crs=new.MODIS_CRS).to_crs("EPSG:4674")
    g.to_file(os.path.join(car, st, f"{st}.gpkg"), layer=lay, driver="GPKG")

muni = os.path.join(d, "muni.gpkg")
gpd.GeoDataFrame({"code_muni": [1, 2]},
                 geometry=[rect(0, 30, 0, 60), rect(30, 60, 0, 60)],
                 crs=new.MODIS_CRS).to_crs("EPSG:4674").to_file(muni, driver="GPKG")

for m in (old, new):
    m.read_mcd64a1_hdf = fake_reader
    m.TILE_STATE_MAP = {"h13v10": ["AA", "BB"]}


def run(m, out, detail):
    if detail:
        os.environ["ESCAPE_DETAIL"] = "1"
    else:
        os.environ.pop("ESCAPE_DETAIL", None)
    m.process_all(mcd, car, muni, out, 2016, 2016)
    return pd.read_csv(os.path.join(out, "fire_escape_classification_monthly.csv"))


ok = True
cols = None
r_old = run(old, os.path.join(d, "o_old"), False)
r_new = run(new, os.path.join(d, "o_new"), False)
r_det = run(new, os.path.join(d, "o_det"), True)
key = ["year", "month", "code_muni"]
for nm, r in (("new default", r_new), ("new detail", r_det)):
    a = r_old.sort_values(key).reset_index(drop=True)
    b = r[a.columns].sort_values(key).reset_index(drop=True)
    same = np.allclose(a.select_dtypes("number"), b.select_dtypes("number"))
    print(f"{nm} == old: {same}"); ok &= same
print(r_old[key + ["n_escaped", "n_contained", "n_uncovered"]].to_string(index=False))

dd = os.path.join(d, "o_det", "detail")
sc = pd.read_csv(os.path.join(dd, "scars_2016_09.csv.gz"))
ov = pd.read_csv(os.path.join(dd, "scar_property_2016_09.csv.gz"))
props = pd.read_csv(os.path.join(dd, "car_properties_AA.csv.gz"))
print(sc.to_string(index=False)); print(ov.to_string(index=False))
# scar 1 (16 px): AA#0 covers 4 px, AA#1 8 px, AA#2 dup of #0 -> union 12 px < sum 16
s1 = sc.loc[sc.n_pixels == 16].iloc[0]
o1 = ov[ov.scar_id == s1.scar_id]
c1 = abs(s1.covered_m2 - 12 * px * px) / (px * px) < 1e-6
c2 = o1.overlap_m2.sum() > s1.covered_m2 * 1.2
c3 = (sc.covered_m2 <= sc.area_m2 + 1e-3).all()
c4 = set(props.columns) >= {"cod_imovel", "status", "created", "prop_row",
                            "area_geom_m2", "is_valid", "state"}
c5 = (props.status == "CA").sum() == 1   # cancelled kept, flagged
c6 = (sc.loc[sc.classification == "uncovered", "covered_m2"] == 0).all()
print("scar1 covered = 12 px:", c1, "| overlaps double count dup:", c2,
      "| covered<=area:", c3, "| prop cols:", c4, "| CA kept:", c5,
      "| uncovered has 0 cover:", c6)
ok &= c1 and c2 and c3 and c4 and c5 and c6

# resume: drop month 10 marker and the final csv, rerun
os.remove(os.path.join(d, "o_det", "parts", "done_2016_10"))
os.remove(os.path.join(d, "o_det", "fire_escape_classification_monthly.csv"))
r_res = run(new, os.path.join(d, "o_det"), True)
a = r_det.sort_values(key).reset_index(drop=True)
b = r_res[a.columns].sort_values(key).reset_index(drop=True)
same = a.equals(b) or np.allclose(a.select_dtypes("number"), b.select_dtypes("number"))
print("resume == first run:", same); ok &= same
print("ALL DETAIL CHECKS PASS" if ok else "DETAIL CHECK FAILED")
