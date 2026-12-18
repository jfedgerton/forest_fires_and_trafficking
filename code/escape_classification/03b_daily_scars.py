#!/usr/bin/env python3
"""
03b_daily_scars.py: space-time burn scars from MCD64A1 burn dates (Jared,
2026-12-16). Part 1 of the daily-scar test: the scar builder only. The CAR
overlay, D0-D6 rules and municipality split are unchanged and are hooked up
in Part 2; this file does not touch 03_classify_fires.py's monthly path.

Rule: two burned pixels belong to the same scar if they are 8-adjacent (or the
same pixel burned twice) AND their burn dates differ by <= W days. Chaining is
allowed, so a fire spreading day by day stays one scar.

Differences from the monthly path (03_classify_fires.py):
  - burn date is kept (absolute day number, so Dec -> Jan rollover is exact)
  - scars link across month boundaries (fixes limitation H4)
  - scars link across MODIS tile edges at the pixel level, on one Brazil-wide
    pixel grid (tiles h10-h14 x v08-v12), instead of unioning polygons
  - a pixel burned twice more than W days apart gives two scars

Streaming over months: a scar is finished once no pixel of a later month can
join it, i.e. when its latest burn day < (first day of next month) - W.
Unfinished scars are carried into the next month and relabelled together with
that month's pixels. This gives exactly the labelling of all months at once
(tested in tests/test_daily_scars.py).

Area attribution: a scar is classified as a whole (escaped / contained by the
whole scar's geometry), but its area goes to months by each pixel's burn date:
scar_pieces() returns one polygon per (scar, calendar month).
"""

import calendar
import importlib.util
import os
from datetime import date

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely
from rasterio.features import shapes as rasterio_shapes
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from shapely.geometry import shape

# Constants shared with the monthly path (one source of truth).
_here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("classify03", os.path.join(_here, "03_classify_fires.py"))
c03 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c03)

TILE = c03.MODIS_TILE_SIZE          # 2400
CELL = c03.MODIS_CELL_SIZE          # 463.31... m
PIXEL_AREA_M2 = c03.PIXEL_AREA_M2
MODIS_CRS = c03.MODIS_CRS

# Brazil-wide pixel grid: tiles h10-h14, v08-v12 (covers every tile in
# TILE_STATE_MAP). Global row = (v - V0) * TILE + r, col = (h - H0) * TILE + c.
H0, H1, V0, V1 = 10, 14, 8, 12
NROW = (V1 - V0 + 1) * TILE
NCOL = (H1 - H0 + 1) * TILE
for _t in c03.TILE_STATE_MAP:
    assert H0 <= int(_t[1:3]) <= H1 and V0 <= int(_t[4:6]) <= V1, _t
GRID_TRANSFORM = c03.get_modis_tile_transform(H0, V0)

# Neighbour offsets, each undirected pair once: same pixel (reburn), right,
# and the three below.
OFFSETS = [(0, 0), (0, 1), (1, -1), (1, 0), (1, 1)]
KEYW = NCOL + 2  # padded row width so col-1 / col+1 never wrap into another row

PIX_COLS = ["row", "col", "day"]


def month_first_last(year, month):
    first = date(year, month, 1).toordinal()
    last = date(year, month, calendar.monthrange(year, month)[1]).toordinal()
    return first, last


def tile_pixels(burn_array, tile_str, year, month):
    """Burned pixels of one tile-month as global (row, col, day).

    day = absolute day number (date.toordinal()). MCD64A1 Burn Date is the
    day of year; values <= 0 are unburned (0), unmapped (-1) or water (-2).
    """
    h, v = int(tile_str[1:3]), int(tile_str[4:6])
    assert H0 <= h <= H1 and V0 <= v <= V1, f"tile {tile_str} outside grid"
    assert burn_array.shape == (TILE, TILE), burn_array.shape
    r, c = np.nonzero(burn_array > 0)
    doy = burn_array[r, c].astype(np.int64)
    assert doy.size == 0 or (doy.min() >= 1 and doy.max() <= 366), "burn date outside 1-366"
    day = date(year, 1, 1).toordinal() + doy - 1
    first, last = month_first_last(year, month)
    bad = (day < first) | (day > last)
    if bad.any():
        raise ValueError(f"{tile_str} {year}-{month:02d}: {bad.sum()} burn dates outside the month")
    return pd.DataFrame({"row": (v - V0) * TILE + r, "col": (h - H0) * TILE + c, "day": day})


def label_pixels(P, W):
    """Space-time connected components of pixels P (row, col, day)."""
    n = len(P)
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    idx = np.arange(n)
    row = P["row"].to_numpy(np.int64)
    col = P["col"].to_numpy(np.int64)
    day = P["day"].to_numpy(np.int64)
    key = row * KEYW + (col + 1)
    B = pd.DataFrame({"b": idx, "k": key, "db": day})
    a_all, b_all = [idx], [idx]  # self loops keep isolated pixels
    for dr, dc in OFFSETS:
        A = pd.DataFrame({"a": idx, "k": (row + dr) * KEYW + (col + dc + 1), "da": day})
        m = A.merge(B, on="k", how="inner")
        keep = (m["da"] - m["db"]).abs() <= W
        if (dr, dc) == (0, 0):
            keep &= m["a"] < m["b"]
        a_all.append(m.loc[keep, "a"].to_numpy())
        b_all.append(m.loc[keep, "b"].to_numpy())
    a = np.concatenate(a_all)
    b = np.concatenate(b_all)
    adj = coo_matrix((np.ones(len(a), dtype=np.int8), (a, b)), shape=(n, n))
    _, lab = connected_components(adj, directed=False)
    return lab.astype(np.int64)


def empty_carry():
    return pd.DataFrame({c: pd.Series(dtype=np.int64) for c in PIX_COLS})


def step_month(carry, next_uid, year, month, P, W):
    """Link one month's pixels P with the carried open pixels.

    Returns (fin, carry, next_uid): fin = pixels of scars finished after this
    month (row, col, day, scar_uid), carry = pixels of scars still open.
    A scar is finished when its latest day < (first day of next month) - W.
    """
    assert W >= 0
    P = P[PIX_COLS].astype(np.int64)
    first, last = month_first_last(year, month)
    assert P.empty or (P["day"].between(first, last).all()), "pixel day outside its month"
    assert carry.empty or carry["day"].max() < first, "carried pixel not before this month"
    n_in = len(carry) + len(P)
    allp = pd.concat([carry, P], ignore_index=True)
    lab = label_pixels(allp, W)
    comp_max = pd.Series(allp["day"].to_numpy()).groupby(lab).max()
    open_comp = comp_max.index[comp_max.to_numpy() >= last + 1 - W]
    is_open = np.isin(lab, open_comp.to_numpy())
    fin = allp.loc[~is_open].copy()
    uniq, inv = np.unique(lab[~is_open], return_inverse=True)
    fin["scar_uid"] = next_uid + inv
    next_uid += len(uniq)
    carry = allp.loc[is_open, PIX_COLS].reset_index(drop=True)
    assert len(fin) + len(carry) == n_in, "pixels lost in streaming"
    return fin.reset_index(drop=True), carry, next_uid


def flush_carry(carry, next_uid, W):
    """Finish every scar still open (end of the stream)."""
    if carry.empty:
        return carry.assign(scar_uid=pd.Series(dtype=np.int64)), next_uid
    lab = label_pixels(carry, W)
    uniq, inv = np.unique(lab, return_inverse=True)
    rest = carry.copy()
    rest["scar_uid"] = next_uid + inv
    return rest.reset_index(drop=True), next_uid + len(uniq)


def build_scars(month_stream, W):
    """Stream months in order; yield finished scars.

    month_stream: iterable of (year, month, P) with P = pixels of that month
    (row, col, day), months consecutive and increasing.
    Yields (year, month, S): S = pixels of scars finished after that month,
    columns row, col, day, scar_uid (unique across the whole stream). The last
    yield also flushes every scar still open.
    """
    carry = empty_carry()
    next_uid = 1
    prev = None
    pending = None
    for year, month, P in month_stream:
        if prev is not None:
            exp = (prev[0] + (prev[1] == 12), prev[1] % 12 + 1)
            assert (year, month) == exp, f"months not consecutive: {prev} -> {(year, month)}"
        prev = (year, month)
        fin, carry, next_uid = step_month(carry, next_uid, year, month, P, W)
        if pending is not None:
            yield pending
        pending = (year, month, fin)
    if pending is not None:
        year, month, fin = pending
        rest, next_uid = flush_carry(carry, next_uid, W)
        if len(rest):
            fin = pd.concat([fin, rest], ignore_index=True)
        yield year, month, fin


def scar_pieces(S):
    """Polygons for finished scars S (row, col, day, scar_uid).

    Returns (scars, pieces):
      scars  one row per scar_uid: whole-scar geometry (union of its pieces),
             n_pixels, area_m2, first_day, last_day, n_months
      pieces one row per (scar_uid, year, month): the pixels burned in that
             calendar month, geometry, n_pixels, area_m2
    Geometries are snapped to a 1 cm grid as in merge_cross_tile_scars().
    """
    cols_s = ["scar_uid", "geometry", "n_pixels", "area_m2", "first_day", "last_day", "n_months"]
    cols_p = ["scar_uid", "year", "month", "geometry", "n_pixels", "area_m2"]
    if S.empty:
        return (gpd.GeoDataFrame(columns=cols_s, geometry="geometry", crs=MODIS_CRS),
                gpd.GeoDataFrame(columns=cols_p, geometry="geometry", crs=MODIS_CRS))
    S = S.copy()
    dts = pd.Series([date.fromordinal(int(d)) for d in S["day"].to_numpy()])
    S["year"] = [d.year for d in dts]
    S["month"] = [d.month for d in dts]
    S["tr"] = S["row"] // TILE
    S["tc"] = S["col"] // TILE
    piece_recs = []
    for (yr, mo), g in S.groupby(["year", "month"], sort=True):
        # within one calendar month a pixel burns once in MCD64A1, so pieces
        # of different scars never share a pixel
        assert not g.duplicated(["row", "col"]).any(), f"pixel twice in {yr}-{mo}"
        npx = g.groupby("scar_uid").size()
        parts_by_uid = {}
        # Vectorise one MODIS tile at a time (bounded raster, <= 2400 x 2400),
        # then join each scar's parts across tile seams below.
        for _, gt in g.groupby(["tr", "tc"], sort=True):
            r0, r1 = int(gt["row"].min()), int(gt["row"].max())
            c0, c1 = int(gt["col"].min()), int(gt["col"].max())
            assert r1 - r0 < TILE and c1 - c0 < TILE
            uids = np.sort(gt["scar_uid"].unique())
            local = np.searchsorted(uids, gt["scar_uid"].to_numpy()) + 1
            arr = np.zeros((r1 - r0 + 1, c1 - c0 + 1), dtype=np.int32)
            arr[gt["row"].to_numpy() - r0, gt["col"].to_numpy() - c0] = local
            tr = GRID_TRANSFORM * rasterio.Affine.translation(c0, r0)
            for gd, val in rasterio_shapes(arr, mask=arr > 0, transform=tr, connectivity=8):
                parts_by_uid.setdefault(int(uids[int(val) - 1]), []).append(shape(gd))
        for uid, parts in parts_by_uid.items():
            # Same repair as merge_cross_tile_scars(): make_valid (an
            # 8-connected part touching itself only at a corner gives an
            # invalid ring), keep polygonal parts, snap to 1 cm so parts meet
            # exactly across tile seams, then union.
            parts = shapely.set_precision(shapely.make_valid(np.array(parts, dtype=object)), grid_size=0.01)
            poly = []
            for p in parts:
                poly.extend(q for q in shapely.get_parts(p) if q.geom_type == "Polygon")
            assert poly, f"scar {uid}: no polygon after repair"
            geom = poly[0] if len(poly) == 1 else shapely.union_all(poly)
            assert geom.is_valid and not geom.is_empty, f"scar {uid}: invalid geometry"
            piece_recs.append({"scar_uid": uid, "year": int(yr), "month": int(mo),
                               "geometry": geom, "n_pixels": int(npx[uid])})
    pieces = gpd.GeoDataFrame(piece_recs, geometry="geometry", crs=MODIS_CRS)
    pieces["area_m2"] = pieces.geometry.area
    assert pieces["n_pixels"].sum() == len(S), "pixels lost in vectorising"
    assert np.allclose(pieces["area_m2"], pieces["n_pixels"] * PIXEL_AREA_M2, rtol=1e-4), \
        "piece area != n_pixels * pixel area"

    summ = S.groupby("scar_uid").agg(n_pixels=("day", "size"), first_day=("day", "min"),
                                     last_day=("day", "max"))
    nmon = pieces.groupby("scar_uid").size().rename("n_months")
    recs = []
    for uid, g in pieces.groupby("scar_uid", sort=True):
        geom = g.geometry.iloc[0] if len(g) == 1 else shapely.union_all(g.geometry.values)
        assert geom.is_valid, f"scar {uid}: invalid whole-scar geometry"
        recs.append({"scar_uid": int(uid), "geometry": geom})
    scars = gpd.GeoDataFrame(recs, geometry="geometry", crs=MODIS_CRS)
    scars = scars.merge(summ, left_on="scar_uid", right_index=True).merge(
        nmon, left_on="scar_uid", right_index=True)
    # area of the union: a pixel reburned inside one scar counts once here,
    # but once per month in pieces
    scars["area_m2"] = scars.geometry.area
    return scars[cols_s], pieces[cols_p]
