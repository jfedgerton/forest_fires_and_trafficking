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
# two months, two adjacent tiles (h13v10, h14v10) with a scar on the edge
# mcd1: h13v10 only (no cross-tile merge) for the old-vs-new equality check;
# old code (1430c42) cannot merge across tiles (float tile-edge mismatch).
mcd1 = os.path.join(d, "mcd1"); os.makedirs(mcd1)
for doy in ("245", "275"):
    for t in ("h13v10", "h14v10"):
        open(os.path.join(mcd, f"MCD64A1.A2016{doy}.{t}.061.x.hdf"), "w").close()
    open(os.path.join(mcd1, f"MCD64A1.A2016{doy}.h13v10.061.x.hdf"), "w").close()

transform = new.get_modis_tile_transform(13, 10)
px = new.MODIS_CELL_SIZE
x0, y0 = transform.c, transform.f


transform14 = new.get_modis_tile_transform(14, 10)
W = new.MODIS_TILE_SIZE


def fake_reader(path):
    if "h14v10" in path:
        arr = np.zeros((60, 60), dtype=np.int16)
        if "A2016245" in path:
            arr[10:13, 0:2] = 250    # right half of the cross-tile scar
        return arr, transform14, "h14v10"
    arr = np.zeros((60, W), dtype=np.int16)  # full width: edge at col W
    if "A2016245" in path:
        arr[10:13, W - 2:W] = 250    # left half of the cross-tile scar
        arr[5:9, 5:9] = 250       # scar 1: 4x4 px
        arr[20:22, 20:22] = 250   # scar 2: 2x2 px
        arr[40, 40] = 250         # scar 3: 1 px, no CAR -> uncovered
    else:
        arr[5:7, 30:34] = 280     # scar 4
        for k in range(3):        # diagonal-only 3-px scar (8-connected)
            arr[30 + k, 40 + k] = 280
        arr[50:53, 10:12] = 280   # scar 5
    return arr, transform, "h13v10"


def cell(r, c):  # pixel (row, col) -> box in MODIS sinusoidal
    return box(x0 + c * px, y0 - (r + 1) * px, x0 + (c + 1) * px, y0 - r * px)


def rect(r0, r1, c0, c1):
    return box(x0 + c0 * px, y0 - r1 * px, x0 + c1 * px, y0 - r0 * px)


# CAR: state AA (WFS style) and BB (portal style), incl. a duplicate overlap
aa = [rect(4, 7, 4, 7), rect(7, 10, 4, 10), rect(4, 7, 4, 7),  # dup of #0
      rect(4, 8, 29, 32), rect(4, 8, 32, 36)]
# cross-tile scar sits on two properties, one per side of the tile edge
aa += [rect(9, 14, W - 4, W), rect(9, 14, W + 0.01, W + 4)]  # 0.01 px off the seam: exact pixel-edge touches are a synthetic artefact
# BB gets an invalid bow-tie polygon overlapping scar 2
from shapely.geometry import Polygon
bowtie = Polygon([(x0 + 18 * px, y0 - 18 * px), (x0 + 24 * px, y0 - 24 * px),
                  (x0 + 24 * px, y0 - 18 * px), (x0 + 18 * px, y0 - 24 * px)])
assert not bowtie.is_valid
bb = [rect(19, 23, 19, 23), rect(49, 54, 9, 13), bowtie,
      rect(29, 31, 39, 41), rect(31, 34, 41, 44)]  # diagonal scar on 2 props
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
                 geometry=[rect(0, 30, 0, W + 60), rect(30, 60, 0, W + 60)],
                 crs=new.MODIS_CRS).to_crs("EPSG:4674").to_file(muni, driver="GPKG")

for m in (old, new):
    m.read_mcd64a1_hdf = fake_reader
    m.TILE_STATE_MAP = {"h13v10": ["AA", "BB"], "h14v10": ["AA"]}


def run(m, out, detail, src=None):
    if detail:
        os.environ["ESCAPE_DETAIL"] = "1"
    else:
        os.environ.pop("ESCAPE_DETAIL", None)
    m.process_all(src or mcd, car, muni, out, 2016, 2016)
    return pd.read_csv(os.path.join(out, "fire_escape_classification_monthly.csv"))


ok = True
cols = None
r_old = run(old, os.path.join(d, "o_old"), False, mcd1)
r_new1 = run(new, os.path.join(d, "o_new1"), False, mcd1)
r_det1 = run(new, os.path.join(d, "o_det1"), True, mcd1)
r_new = run(new, os.path.join(d, "o_new"), False)
r_det = run(new, os.path.join(d, "o_det"), True)
key = ["year", "month", "code_muni"]
a = r_new.sort_values(key).reset_index(drop=True)
b = r_det[a.columns].sort_values(key).reset_index(drop=True)
same = np.allclose(a.select_dtypes("number"), b.select_dtypes("number"))
print(f"2-tile: new detail == new default: {same}"); ok &= same
for nm, r in (("1-tile new default", r_new1), ("1-tile new detail", r_det1)):
    a = r_old.sort_values(key).reset_index(drop=True)
    b = r[a.columns].sort_values(key).reset_index(drop=True)
    # counts must match exactly; areas to 1e-4 relative (the 1 cm snap in
    # the merge moves scar area by ~1e-5)
    cnt = [c for c in a.columns if c.startswith("n_") or c == "max_properties_crossed"]
    same = (a[cnt].values == b[cnt].values).all() and np.allclose(
        a.select_dtypes("number"), b.select_dtypes("number"), rtol=1e-4)
    print(f"{nm} == old: {same}"); ok &= same
    if not same:
        for c in a.select_dtypes("number").columns:
            dif = (a[c] - b[c]).abs().max()
            if dif > 0:
                print(f"   {c}: max abs diff {dif:.6g} (max {a[c].abs().max():.6g})")
print(r_old[key + ["n_escaped", "n_contained", "n_uncovered"]].to_string(index=False))
# classification strings, scar by scar, old vs new detail
sj = pd.concat([pd.read_csv(os.path.join(d, "o_det", "detail", f"scars_2016_{mm}.csv.gz"))
                for mm in ("09", "10")])
n_cls_new = sj.groupby(["month", "classification"]).size()
n_cls_old = (r_old.groupby("month")[["n_escaped", "n_contained", "n_uncovered"]]
             .sum().stack())
print(n_cls_new.to_string())
ok &= int(n_cls_new.sum()) == len(sj)
# the cross-tile scar is merged (6 px) and escaped
xt = sj[(sj.month == 9) & (sj.n_pixels == 12)]  # 3x2 px on each side
c0 = len(xt) == 1 and xt.classification.iloc[0] == "escaped"
print("cross-tile scar merged + escaped:", c0); ok &= c0
# diagonal-only scar stays ONE 8-connected scar through the merge (2 tiles)
dg = sj[(sj.month == 10) & (sj.n_pixels == 3)]
c0b = len(dg) == 1 and dg.classification.iloc[0] == "escaped"
print("diagonal scar kept whole (3 px, escaped):", c0b, len(dg)); ok &= c0b

dd = os.path.join(d, "o_det", "detail")
sc = pd.read_csv(os.path.join(dd, "scars_2016_09.csv.gz"))
ov = pd.read_csv(os.path.join(dd, "scar_property_2016_09.csv.gz"))
props = pd.read_csv(os.path.join(dd, "car_properties_AA.csv.gz"))
print(sc.to_string(index=False)); print(ov.to_string(index=False))
# scar 1 (16 px): AA#0 covers 4 px, AA#1 8 px, AA#2 dup of #0 -> union 12 px < sum 16
s1 = sc.loc[sc.n_pixels == 16].iloc[0]
o1 = ov[ov.scar_id == s1.scar_id]
# 1e-3 px tolerance: the 1 cm snap in the cross-tile merge moves area slightly
c1 = abs(s1.covered_m2 - 12 * px * px) / (px * px) < 1e-3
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

# per-municipality coverage adds up to scar coverage
sm = pd.read_csv(os.path.join(dd, "scar_muni_2016_09.csv.gz"))
cm = sm.groupby("scar_id").covered_m2.sum()
c7 = np.allclose(cm.reindex(sc.scar_id).fillna(0).values, sc.covered_m2.values)
c8 = (sm.covered_m2 <= sm.intersection_area_m2 + 1e-3).all()
print("muni coverage sums to scar coverage:", c7, "| <= muni area:", c8)
ok &= c7 and c8
# scar polygons stored
gg = gpd.read_file(os.path.join(dd, "scar_geom_2016_09.gpkg"))
c9 = len(gg) == len(sc)
print("scar geometry stored:", c9); ok &= c9
# manifest guards a resume with different settings
os.environ["CAR_DROP_CANCELLED"] = "1"
try:
    run(new, os.path.join(d, "o_det"), True); print("manifest NOT enforced"); ok = False
except RuntimeError as e:
    print("manifest mismatch caught")
os.environ.pop("CAR_DROP_CANCELLED")
c10 = not any(f.endswith(".tmp") or f.startswith("tmp_") for f in os.listdir(dd))
print("no temp files left:", c10); ok &= c10
# 05_escape_definitions.py on the detail output (argv[3]): D0 must reproduce
# 03 (asserted inside 05); dropping CA turns the cross-tile and diagonal scars
# (each on one active + one cancelled property) from escaped to contained.
if len(sys.argv) > 3:
    import subprocess
    r = subprocess.run([sys.executable, "-I", sys.argv[3], "--esc_dir",
                        os.path.join(d, "o_det")], capture_output=True, text=True)
    print(r.stdout[-1500:]); print(r.stderr[-1500:])
    ok &= r.returncode == 0 and "D0 reproduces 03" in r.stdout
    defs = os.path.join(d, "o_det", "definitions")
    q0 = pd.read_csv(os.path.join(defs, "escape_quarterly_D0_base.csv"))
    q1 = pd.read_csv(os.path.join(defs, "escape_quarterly_D1_noCA.csv"))
    d_esc = q0.n_escaped_scars.sum() - q1.n_escaped_scars.sum()
    print("D1 removes 2 escaped scars (cross-tile, diagonal):", d_esc == 2, d_esc)
    ok &= d_esc == 2
# Edge/corner-touching properties: intersections are lines/points (zero
# area). covered_gdf must hold only polygons (gpd.overlay with municipalities
# crashed on mixed types in the national run, job 58708434) and coverage
# must be unchanged. Built directly in MODIS CRS so the touches are exact.
scar = rect(100, 104, 100, 104)                       # 16 px
props = [rect(100, 102, 100, 104),                    # covers 8 px
         rect(104, 108, 100, 104),                    # shares the bottom edge
         rect(96, 100, 96, 100),                      # touches a corner only
         rect(100, 104, 104, 108),                    # shares the right edge
         rect(103, 104, 100, 101)]                    # separate 1 px: 2 polygon parts
cls = gpd.GeoDataFrame({"scar_id": [7, 8], "n_pixels": [16, 1],
                        "area_m2": [scar.area, px * px], "n_properties": [4, 1],
                        "classification": ["escaped", "contained"]},
                       geometry=[scar, rect(200, 201, 200, 201)], crs=new.MODIS_CRS)
cg = gpd.GeoDataFrame({"state": ["ZZ"] * 5, "prop_row": [0, 1, 2, 3, 4]},
                      geometry=props, crs=new.MODIS_CRS)
pr = pd.DataFrame({"scar_id": [7, 7, 7, 7, 7, 8], "car_idx": [0, 1, 2, 3, 4, 1]})
s_df, o_df, c_gdf = new.scar_detail_tables(cls, cg, pr)
c11 = (c_gdf.geom_type.isin(["Polygon", "MultiPolygon"]).all()
       and list(c_gdf.scar_id) == [7]
       and c_gdf.geom_type.iloc[0] == "MultiPolygon"
       and abs(s_df.set_index("scar_id").covered_m2[7] - 9 * px * px) < 1e-3
       and s_df.set_index("scar_id").covered_m2[8] == 0.0)
mu = gpd.GeoDataFrame({"code_muni": [1]}, geometry=[rect(90, 110, 90, 110)],
                      crs=new.MODIS_CRS)
ov = gpd.overlay(c_gdf, mu, how="intersection")
c11 &= abs(ov.geometry.area.sum() - 9 * px * px) < 1e-3
print("touching properties: polygons only, coverage unchanged:", c11); ok &= c11
print("ALL DETAIL CHECKS PASS" if ok else "DETAIL CHECK FAILED")
