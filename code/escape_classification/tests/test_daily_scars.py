# Synthetic tests for 03b_daily_scars.py (space-time burn scars).
#   a  two adjacent patches 20 days apart split at W = 4
#   b  a fire spreading 1 pixel per day for 10 days stays one scar
#   c  a fire burning 28 Aug - 5 Sep links across the month boundary; area is
#      split between the Aug and Sep pieces
#   d  W >= month length reproduces the monthly path (03 vectorize + cross-tile
#      merge) scar for scar within one month, and the 8-connected labelling
#   e  Dec -> Jan rollover links
#   f  a fire crossing a tile edge (h13v10 | h14v10) is one scar
#   g  a pixel burned twice > W days apart gives two scars; <= W days, one
#   h  streaming month by month == labelling all months at once (random data,
#      several W)
# Run: python tests/test_daily_scars.py   (from code/escape_classification)
import importlib.util
import os
import sys
import types
from datetime import date

import numpy as np
import pandas as pd
from scipy.ndimage import label as ndimage_label

np.random.seed(123)
here = os.path.dirname(os.path.abspath(__file__))

# pyhdf is only needed to read real HDFs; stub it so 03 imports locally.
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


ds = load("daily", os.path.join(here, "..", "03b_daily_scars.py"))
c03 = ds.c03
TILE = ds.TILE


def doy(y, m, d):
    return date(y, m, d).timetuple().tm_yday


def blank():
    return np.zeros((TILE, TILE), dtype=np.int16)


def run(months, W):
    """months: list of (year, month, {tile: array}). Returns all finished pixels."""
    stream = []
    for y, m, tiles in months:
        parts = [ds.tile_pixels(a, t, y, m) for t, a in tiles.items()]
        stream.append((y, m, pd.concat(parts, ignore_index=True)))
    out = [S for _, _, S in ds.build_scars(stream, W)]
    S = pd.concat(out, ignore_index=True)
    n_in = sum(len(p) for _, _, p in stream)
    assert len(S) == n_in, "pixel count changed"
    return S


def n_scars(S):
    return S["scar_uid"].nunique()


results = []


def check(name, ok):
    results.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name)


# ---- a: two adjacent patches 20 days apart, W = 4 ----
a = blank()
a[100:105, 100:105] = doy(2019, 8, 2)
a[100:105, 105:110] = doy(2019, 8, 22)          # touches the first patch
S = run([(2019, 8, {"h13v10": a})], W=4)
check("a two adjacent patches 20 days apart -> 2 scars at W=4", n_scars(S) == 2)
S = run([(2019, 8, {"h13v10": a})], W=31)
check("a (control) same patches at W=31 -> 1 scar", n_scars(S) == 1)

# ---- b: spreading 1 pixel per day for 10 days ----
b = blank()
for k in range(10):
    b[200, 200 + k] = doy(2019, 8, 1 + k)
S = run([(2019, 8, {"h13v10": b})], W=1)
check("b 1 px/day for 10 days -> 1 scar at W=1", n_scars(S) == 1)
S = run([(2019, 8, {"h13v10": b})], W=0)
check("b (control) W=0 -> 10 scars", n_scars(S) == 10)

# ---- c: 28 Aug - 5 Sep across the month boundary ----
aug, sep = blank(), blank()
days = [date(2019, 8, 28 + k) if k < 4 else date(2019, 9, k - 3) for k in range(9)]
for k, dd in enumerate(days):
    (aug if dd.month == 8 else sep)[300, 300 + k] = dd.timetuple().tm_yday
S = run([(2019, 8, {"h13v10": aug}), (2019, 9, {"h13v10": sep})], W=2)
scars, pieces = ds.scar_pieces(S)
check("c 28 Aug-5 Sep -> 1 scar across months", n_scars(S) == 1 and len(scars) == 1)
check("c pieces: Aug 4 px + Sep 5 px, areas add up",
      sorted(pieces["n_pixels"]) == [4, 5]
      and np.isclose(pieces["area_m2"].sum(), scars["area_m2"].iloc[0])
      and int(scars["n_months"].iloc[0]) == 2)
S2 = run([(2019, 8, {"h13v10": aug}), (2019, 9, {"h13v10": sep}), (2019, 10, {"h13v10": blank()})], W=2)
check("c scar finished once, uid stable with a trailing empty month", n_scars(S2) == 1)

# ---- d + f: random month over two tiles vs the monthly path ----
rng = np.random.default_rng(123)
t13, t14 = blank(), blank()
box13 = rng.random((300, 300)) < 0.35          # right edge of h13v10
box14 = rng.random((300, 300)) < 0.35          # left edge of h14v10
t13[1000:1300, TILE - 300:] = np.where(box13, rng.integers(doy(2019, 8, 1), doy(2019, 8, 31) + 1, (300, 300)), 0)
t14[1000:1300, :300] = np.where(box14, rng.integers(doy(2019, 8, 1), doy(2019, 8, 31) + 1, (300, 300)), 0)
S = run([(2019, 8, {"h13v10": t13, "h14v10": t14})], W=31)
scars, pieces = ds.scar_pieces(S)
old = c03.merge_cross_tile_scars([
    c03.vectorize_burn_scars(t13, c03.get_modis_tile_transform(13, 10)),
    c03.vectorize_burn_scars(t14, c03.get_modis_tile_transform(14, 10))])
new_a = np.sort(scars["area_m2"].to_numpy())
old_a = np.sort(old["area_m2"].to_numpy())
check(f"d W=31 same number of scars as monthly path ({len(new_a)} vs {len(old_a)})", len(new_a) == len(old_a))
check("d W=31 scar areas match monthly path (sorted, rtol 1e-6)",
      len(new_a) == len(old_a) and np.allclose(new_a, old_a, rtol=1e-6))
mos = np.zeros((300, 600), dtype=np.int32)
mos[:, :300] = box13; mos[:, 300:] = box14
_, n8 = ndimage_label(mos, structure=np.ones((3, 3)))
check(f"d W=31 == 8-connected labelling of the mosaic ({n_scars(S)} vs {n8})", n_scars(S) == n8)
# same geometry, scar for scar: match by union area of symmetric difference
og = old.geometry.values; ng = scars.geometry.values
import shapely
tree = shapely.STRtree(og)
ok_geom = True
for g in ng:
    cand = tree.query(g, predicate="intersects")
    match = [i for i in cand if abs(og[i].area - g.area) < 1 and og[i].symmetric_difference(g).area < 1]
    ok_geom &= len(match) == 1
check("d W=31 every scar geometry matches one monthly-path scar", ok_geom)

f13, f14 = blank(), blank()
f13[500:503, TILE - 3:] = doy(2019, 8, 10)
f14[500:503, :3] = doy(2019, 8, 11)
S = run([(2019, 8, {"h13v10": f13, "h14v10": f14})], W=2)
check("f fire across the h13v10|h14v10 edge -> 1 scar", n_scars(S) == 1)
S = run([(2019, 8, {"h13v10": f13, "h14v10": f14})], W=0)
check("f (control) 1 day apart at W=0 -> 2 scars", n_scars(S) == 2)
v11 = blank(); v11[:2, 600:602] = doy(2019, 8, 10)
v10 = blank(); v10[TILE - 2:, 601:603] = doy(2019, 8, 10)
S = run([(2019, 8, {"h13v10": v10, "h13v11": v11})], W=0)
check("f fire across the h13v10/h13v11 (vertical) edge -> 1 scar", n_scars(S) == 1)

# ---- e: Dec -> Jan rollover ----
dec, jan = blank(), blank()
dec[700, 700] = doy(2019, 12, 30); dec[700, 701] = doy(2019, 12, 31)
jan[700, 702] = doy(2020, 1, 1); jan[700, 703] = doy(2020, 1, 2)
S = run([(2019, 12, {"h13v10": dec}), (2020, 1, {"h13v10": jan})], W=1)
check("e 30 Dec-2 Jan -> 1 scar across the year", n_scars(S) == 1)
jan2 = blank(); jan2[700, 702] = doy(2020, 1, 20)
S = run([(2019, 12, {"h13v10": dec}), (2020, 1, {"h13v10": jan2})], W=4)
check("e (control) 31 Dec vs 20 Jan at W=4 -> 2 scars", n_scars(S) == 2)

# ---- g: reburn of the same pixel ----
g8, g9 = blank(), blank()
g8[800, 800] = doy(2019, 8, 5); g9[800, 800] = doy(2019, 9, 20)
S = run([(2019, 8, {"h13v10": g8}), (2019, 9, {"h13v10": g9})], W=4)
scars, pieces = ds.scar_pieces(S)
check("g same pixel 5 Aug and 20 Sep at W=4 -> 2 scars", n_scars(S) == 2 and len(scars) == 2)
g8b, g9b = blank(), blank()
g8b[800, 800] = doy(2019, 8, 30); g9b[800, 800] = doy(2019, 9, 2)
S = run([(2019, 8, {"h13v10": g8b}), (2019, 9, {"h13v10": g9b})], W=4)
scars, pieces = ds.scar_pieces(S)
check("g same pixel 30 Aug and 2 Sep at W=4 -> 1 scar, 2 pieces, union area = 1 px",
      n_scars(S) == 1 and len(pieces) == 2
      and np.isclose(scars["area_m2"].iloc[0], ds.PIXEL_AREA_M2, rtol=1e-4)
      and np.isclose(pieces["area_m2"].sum(), 2 * ds.PIXEL_AREA_M2, rtol=1e-4))

# ---- h: streaming == all months at once ----
ok_h = True
months = [(2019, 6), (2019, 7), (2019, 8), (2019, 9), (2019, 10)]
for W in (0, 2, 4, 8, 20):
    rng = np.random.default_rng(123 + W)
    stream_tiles = []
    for y, m in months:
        t = blank()
        first, last = doy(y, m, 1), doy(y, m, 1) + ds.calendar.monthrange(y, m)[1] - 1
        blk = rng.random((80, 80)) < 0.25
        t[50:130, 50:130] = np.where(blk, rng.integers(first, last + 1, (80, 80)), 0)
        stream_tiles.append((y, m, {"h13v10": t}))
    S = run(stream_tiles, W)
    allp = pd.concat([ds.tile_pixels(a, "h13v10", y, m) for y, m, d in stream_tiles for a in d.values()],
                     ignore_index=True)
    lab = ds.label_pixels(allp, W)
    A = allp.assign(lab=lab)
    M = A.merge(S, on=["row", "col", "day"], how="inner")
    same = (len(M) == len(S) == len(A)
            and M.groupby("lab")["scar_uid"].nunique().max() == 1
            and M.groupby("scar_uid")["lab"].nunique().max() == 1)
    print(f"   h W={W}: {n_scars(S)} scars streaming, {len(np.unique(lab))} all at once, identical={same}")
    ok_h &= same
check("h streaming month by month == labelling all months at once (W 0,2,4,8,20)", ok_h)

# ---- i: independent all-pairs oracle (GPT audit G-003) ----
def oracle(P, W):
    """Union-find over every pixel pair: join if Chebyshev distance <= 1
    (incl. the same pixel) and |day difference| <= W. O(n^2); small n only."""
    r = P["row"].to_numpy(); c = P["col"].to_numpy(); d = P["day"].to_numpy()
    n = len(P); parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i in range(n):
        for j in range(i + 1, n):
            if abs(r[i] - r[j]) <= 1 and abs(c[i] - c[j]) <= 1 and abs(d[i] - d[j]) <= W:
                parent[find(i)] = find(j)
    return np.array([find(i) for i in range(n)])


def same_partition(S, P, W):
    lab = oracle(P, W)
    A = P.assign(lab=lab)
    M = A.merge(S, on=["row", "col", "day"], how="inner")
    return (len(M) == len(S) == len(A)
            and M.groupby("lab")["scar_uid"].nunique().max() == 1
            and M.groupby("scar_uid")["lab"].nunique().max() == 1)


ok_i = True
months_i = [(2019, 6), (2019, 7), (2019, 8), (2019, 9), (2019, 10), (2019, 11), (2019, 12), (2020, 1)]
for W in (0, 1, 3, 8, 31, 61):
    rng = np.random.default_rng(123 + 1000 + W)
    stream_tiles = []
    for k, (y, m) in enumerate(months_i):
        t = blank()
        if k != 3:  # one fully empty month in the middle
            first = doy(y, m, 1); last = first + ds.calendar.monthrange(y, m)[1] - 1
            blk = rng.random((14, 14)) < 0.3
            t[20:34, 20:34] = np.where(blk, rng.integers(first, last + 1, (14, 14)), 0)
        stream_tiles.append((y, m, {"h13v10": t}))
    S = run(stream_tiles, W)
    P = pd.concat([ds.tile_pixels(a, "h13v10", y, m) for y, m, d in stream_tiles for a in d.values()],
                  ignore_index=True)
    same = same_partition(S, P, W)
    print(f"   i W={W}: {n_scars(S)} scars streaming, {len(np.unique(oracle(P, W)))} oracle, identical={same}")
    ok_i &= same
check("i streaming == independent all-pairs oracle (W 0,1,3,8,31,61; empty month; Dec->Jan)", ok_i)

# exact W cutoff across a month end: 31 Aug vs 4 Sep is 4 days
c8, c9 = blank(), blank()
c8[900, 900] = doy(2019, 8, 31); c9[900, 901] = doy(2019, 9, 4)
S4 = run([(2019, 8, {"h13v10": c8}), (2019, 9, {"h13v10": c9})], W=4)
S3 = run([(2019, 8, {"h13v10": c8}), (2019, 9, {"h13v10": c9})], W=3)
check("i exact cutoff: 4 days apart joins at W=4, not at W=3", n_scars(S4) == 1 and n_scars(S3) == 2)

# W longer than a month: chain 10 Jun -> (empty Jul) -> 5 Aug at W=60
j6, j7, j8 = blank(), blank(), blank()
j6[950, 950] = doy(2019, 6, 10); j8[950, 951] = doy(2019, 8, 5)
S = run([(2019, 6, {"h13v10": j6}), (2019, 7, {"h13v10": j7}), (2019, 8, {"h13v10": j8})], W=60)
check("i W=60 links 10 Jun and 5 Aug across an empty month", n_scars(S) == 1)

# fully empty stream
S = run([(2019, 8, {"h13v10": blank()}), (2019, 9, {"h13v10": blank()})], W=4)
sc, pc = ds.scar_pieces(S)
check("i fully empty stream -> 0 scars, empty outputs", len(S) == 0 and len(sc) == 0 and len(pc) == 0)

# outer grid corners: global (0, NCOL-1) [h14v08] and (1, 0) [h10v08] must not join
k14, k10 = blank(), blank()
k14[0, TILE - 1] = doy(2019, 8, 10); k10[1, 0] = doy(2019, 8, 10)
S = run([(2019, 8, {"h14v08": k14, "h10v08": k10})], W=31)
check("i outer grid corners (0,NCOL-1) and (1,0) stay separate", n_scars(S) == 2)
k12 = blank(); k12[TILE - 1, TILE - 1] = doy(2019, 8, 10)   # bottom-right of the whole grid
k12b = blank(); k12b[TILE - 1, 0] = doy(2019, 8, 10)         # bottom-left of the whole grid
S = run([(2019, 8, {"h14v12": k12, "h10v12": k12b})], W=31)
check("i bottom grid corners stay separate", n_scars(S) == 2)

# diagonal-only scar (GPT audit G-001): (0,0),(1,1) same day
dg = blank(); dg[1200, 1200] = doy(2019, 8, 10); dg[1201, 1201] = doy(2019, 8, 10)
dg[1202, 1200] = doy(2019, 8, 10)                            # second diagonal touch
S = run([(2019, 8, {"h13v10": dg})], W=0)
sc, pc = ds.scar_pieces(S)
check("i diagonal-only scar: 1 scar, valid geometry, area = 3 px",
      n_scars(S) == 1 and len(sc) == 1 and sc.geometry.iloc[0].is_valid
      and np.isclose(sc["area_m2"].iloc[0], 3 * ds.PIXEL_AREA_M2, rtol=1e-4))
# diagonal-only scar crossing a tile corner (h13v10 bottom-right -> h14v11 top-left)
q1, q2 = blank(), blank()
q1[TILE - 1, TILE - 1] = doy(2019, 8, 10); q2[0, 0] = doy(2019, 8, 10)
S = run([(2019, 8, {"h13v10": q1, "h14v11": q2})], W=0)
sc, pc = ds.scar_pieces(S)
check("i diagonal scar across a tile corner: 1 scar, 1 piece, valid, area = 2 px",
      n_scars(S) == 1 and len(pc) == 1 and sc.geometry.iloc[0].is_valid
      and np.isclose(pc["area_m2"].iloc[0], 2 * ds.PIXEL_AREA_M2, rtol=1e-4))

# ---- input checks fail loudly ----
bad = blank(); bad[0, 0] = doy(2019, 9, 3)
try:
    ds.tile_pixels(bad, "h13v10", 2019, 8); raised = False
except ValueError:
    raised = True
check("burn date outside the file's month raises", raised)

n_fail = sum(not ok for _, ok in results)
print(f"\n{len(results) - n_fail}/{len(results)} passed")
sys.exit(1 if n_fail else 0)
