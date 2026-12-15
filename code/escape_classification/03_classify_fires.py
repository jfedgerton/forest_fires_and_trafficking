#!/usr/bin/env python3
"""
03_classify_fires.py
Classify fire scars as 'escaped' vs 'contained' by overlaying MCD64A1
burn scar polygons with CAR property boundaries.

Logic:
  1. Load MCD64A1 monthly burn rasters for ALL tiles in a given month
  2. Extract BurnDate band (>0 = burned, with day-of-year)
  3. Vectorize contiguous burned pixel clusters into polygons
  4. Merge burn scar polygons that touch across tile boundaries (H3)
  5. Load CAR property boundaries for the relevant state(s)
  6. Spatial join: for each burn scar polygon, count how many
     CAR properties it overlaps
  7. Classify:
     - escaped: burn scar overlaps >1 CAR property
     - contained: burn scar overlaps <=1 CAR property
     - uncovered: burn scar in area with no CAR registration
  8. Intersect with municipality boundaries using geometric overlay
     so area is attributed proportionally, not double-counted (H2)

Known limitations:
  - H4: No temporal clustering across months. A fire burning Aug-Sep
    appears as two separate scars. Mitigated by quarterly aggregation.
  - H5: CAR boundaries are a single snapshot (current registration).
    Property lines changed 2012-2024; most reliable post-2014.

Output per municipality-month:
  - n_scars, n_escaped, n_contained, n_uncovered: scar counts
  - area_*_km2: actual intersection area within each municipality (H2)
  - pct_escaped: share of total burn area from escaped fires
  - max_scar_area_km2: area of the largest individual scar
  - max_properties_crossed: max number of properties crossed by any scar
  - n_failed_tiles: number of tiles that failed processing (H6)

Usage:
  python 03_classify_fires.py --mcd64_dir data/mcd64a1 --car_dir data/car \
      --muni_shp data/municipios_2022.shp --out_dir output/escape
  python 03_classify_fires.py --sample  # test with sample data
"""

import argparse
import os
import sys
import warnings
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyogrio
import rasterio
import shapely
from pyhdf.SD import SD, SDC
from rasterio.features import shapes as rasterio_shapes
from scipy.ndimage import label as ndimage_label
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from shapely.geometry import shape
from shapely.ops import unary_union


warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)


# MODIS sinusoidal grid parameters
MODIS_TILE_SIZE = 2400  # pixels per tile at 500m
MODIS_CELL_SIZE = 463.31271653  # meters per pixel
MODIS_UPPER_LEFT_X = -20015109.354
MODIS_UPPER_LEFT_Y = 10007554.677
PIXEL_AREA_M2 = MODIS_CELL_SIZE ** 2  # ~0.2146 km2 per pixel

# MODIS sinusoidal CRS — uses a SPHERE (R=6371007.181), NOT WGS84 ellipsoid.
# Using WGS84 would cause 7-15 km displacement across Brazil.
MODIS_CRS = "+proj=sinu +lon_0=0 +x_0=0 +y_0=0 +R=6371007.181 +units=m +no_defs"

# Mapping of MODIS tiles to Brazilian states (approximate, over-inclusive
# to avoid missing CAR data; extra states only add loading cost).
# TODO: derive programmatically by intersecting MODIS tile footprints
# with IBGE state boundaries for exact mapping.
TILE_STATE_MAP = {
    # Western Amazon tiles (C4: added for full Brazil coverage)
    "h10v08": ["RR", "AM"],
    "h10v09": ["AM"],
    "h10v10": ["AM", "AC"],
    "h11v08": ["RR", "AM"],
    "h11v09": ["AM"],
    "h11v10": ["AM", "RO", "AC"],
    # Central/eastern tiles (C5: fixed PA, DF, MS omissions; removed AC from h12)
    "h12v08": ["RR", "AM", "AP", "PA"],
    "h12v09": ["AM", "PA", "MT"],
    "h12v10": ["MT", "RO", "MS", "GO"],
    "h12v11": ["MT", "MS", "PR", "SC", "RS"],
    "h13v08": ["AP", "PA", "MA"],
    "h13v09": ["PA", "MA", "TO", "PI", "MT", "GO"],
    "h13v10": ["TO", "GO", "MT", "MS", "MG", "BA", "DF", "PI", "MA"],
    "h13v11": ["SP", "PR", "SC", "RS", "MS", "MG"],
    "h13v12": ["RS"],
    "h14v09": ["MA", "PI", "CE", "RN", "PB", "PE", "AL", "SE", "BA"],
    "h14v10": ["BA", "MG", "ES", "RJ", "SE"],
    "h14v11": ["SP", "RJ", "ES", "MG", "PR"],
}


def get_modis_tile_transform(h, v):
    """Get the affine transform for a MODIS sinusoidal tile."""
    x_min = MODIS_UPPER_LEFT_X + h * MODIS_TILE_SIZE * MODIS_CELL_SIZE
    y_max = MODIS_UPPER_LEFT_Y - v * MODIS_TILE_SIZE * MODIS_CELL_SIZE
    transform = rasterio.transform.from_origin(
        x_min, y_max, MODIS_CELL_SIZE, MODIS_CELL_SIZE
    )
    return transform


def read_mcd64a1_hdf(filepath):
    """
    Read BurnDate band from an MCD64A1 HDF-EOS2 (HDF4) file.
    Uses pyhdf to read HDF4 files (rasterio/GDAL lacks HDF4 driver on this system).

    Returns (burn_array, transform, tile_str).
    burn_array: 2D array where >0 means burned (value = day of year).
    """
    # Extract tile h,v from filename first
    basename = os.path.basename(filepath)
    parts = basename.split(".")
    tile_str = None
    for p in parts:
        if p.startswith("h") and "v" in p and len(p) == 6:
            tile_str = p
            break

    if tile_str is None:
        raise ValueError(f"Cannot parse tile from filename: {basename}")

    h = int(tile_str[1:3])
    v = int(tile_str[4:6])

    # Read Burn Date using pyhdf (rasterio/GDAL lacks HDF4 driver on this system)
    hdf = SD(str(filepath), SDC.READ)
    try:
        burn_sds = hdf.select("Burn Date")
        burn_data = burn_sds.get()
    finally:
        hdf.end()

    # Verify expected shape (500m product = 2400x2400)
    assert burn_data.shape == (MODIS_TILE_SIZE, MODIS_TILE_SIZE), (
        f"Expected ({MODIS_TILE_SIZE}, {MODIS_TILE_SIZE}), "
        f"got {burn_data.shape} for {basename}"
    )

    transform = get_modis_tile_transform(h, v)
    return burn_data, transform, tile_str


def vectorize_burn_scars(burn_array, transform, min_pixels=1):
    """
    Convert a burned-area raster into contiguous burn scar polygons.

    Steps:
      1. Create binary mask (burned = 1, unburned = 0)
      2. Label connected components (8-connectivity)
      3. Vectorize each component into a polygon (8-connectivity to match)
      4. Filter by minimum size

    Returns GeoDataFrame with columns: geometry, scar_id, n_pixels, area_m2
    """
    burned = (burn_array > 0).astype(np.int32)

    if burned.sum() == 0:
        return gpd.GeoDataFrame(
            columns=["geometry", "scar_id", "n_pixels", "area_m2"],
            crs=MODIS_CRS,
        )

    # Connected components (8-connectivity)
    structure = np.ones((3, 3), dtype=np.int32)  # 8-connectivity kernel
    labeled, n_features = ndimage_label(burned, structure=structure)

    if n_features == 0:
        return gpd.GeoDataFrame(
            columns=["geometry", "scar_id", "n_pixels", "area_m2"],
            crs=MODIS_CRS,
        )

    # Vectorize labeled array
    # H1 FIX: use connectivity=8 to match 8-conn labeling above.
    # Default connectivity=4 would split diagonally-connected scars
    # into separate polygons despite sharing the same label.
    records = []
    for geom_dict, scar_id in rasterio_shapes(
        labeled.astype(np.int32),
        transform=transform,
        connectivity=8,
    ):
        if scar_id == 0:  # background
            continue

        geom = shape(geom_dict)
        n_pixels = int((labeled == int(scar_id)).sum())

        if n_pixels < min_pixels:
            continue

        records.append({
            "geometry": geom,
            "scar_id": int(scar_id),
            "n_pixels": n_pixels,
            "area_m2": n_pixels * PIXEL_AREA_M2,
        })

    if not records:
        return gpd.GeoDataFrame(
            columns=["geometry", "scar_id", "n_pixels", "area_m2"],
            crs=MODIS_CRS,
        )

    return gpd.GeoDataFrame(records, crs=MODIS_CRS)


def merge_cross_tile_scars(scars_list):
    """
    Merge burn scar polygons that touch across MODIS tile boundaries (H3 fix).

    Tiles are processed independently, so a fire crossing a tile edge
    becomes two separate scars. This function unions all scar polygons
    for a given month: touching polygons merge into one scar.

    Since MODIS pixels are on a regular grid with exact coordinates,
    scar polygons from adjacent tiles share edges precisely at tile
    boundaries — no buffering needed.

    Args:
        scars_list: list of GeoDataFrames from vectorize_burn_scars

    Returns GeoDataFrame with merged scars (new sequential scar_ids).
    """
    all_scars = pd.concat(scars_list, ignore_index=True)
    if all_scars.empty:
        return all_scars

    # Ensure valid geometries
    all_scars["geometry"] = all_scars["geometry"].make_valid()
    # Snap to a 1 cm grid: tile origins are computed in floating point, so a
    # shared tile edge differs by ~1e-9 m between neighbouring tiles and
    # unary_union would never merge scars that touch across it.
    all_scars["geometry"] = shapely.set_precision(
        all_scars["geometry"].values, grid_size=0.01)

    # Keep each scar's identity: make_valid turns an 8-connected scar whose
    # pixels touch only diagonally into a MultiPolygon, and the old
    # union-then-explode split it into 4-connected pieces (undoing H1).
    # Instead, join only scars that touch each other (edge or corner), which
    # within a tile never happens (8-conn labels are separated by >= 1 px),
    # so only scars meeting across a tile seam are combined.
    geoms = all_scars["geometry"].values
    polygonal = []
    for g in geoms:
        if g.geom_type in ("Polygon", "MultiPolygon"):
            polygonal.append(g)
        else:  # GeometryCollection from make_valid: keep polygon parts
            parts = [p for p in shapely.get_parts(g)
                     if p.geom_type in ("Polygon", "MultiPolygon")]
            polygonal.append(shapely.union_all(parts) if parts else None)
    keep = np.array([g is not None and not g.is_empty for g in polygonal])
    geoms = np.array(polygonal, dtype=object)[keep]
    if len(geoms) == 0:
        return gpd.GeoDataFrame(
            columns=["geometry", "scar_id", "n_pixels", "area_m2"],
            crs=MODIS_CRS,
        )

    tree = shapely.STRtree(geoms)
    left, right = tree.query(geoms, predicate="intersects")
    adj = coo_matrix((np.ones(len(left)), (left, right)),
                     shape=(len(geoms), len(geoms)))
    n_comp, comp = connected_components(adj, directed=False)

    records = []
    order = np.argsort(comp, kind="stable")
    comp_sorted = comp[order]
    starts = np.flatnonzero(np.r_[True, comp_sorted[1:] != comp_sorted[:-1]])
    ends = np.r_[starts[1:], len(comp_sorted)]
    for i, (st, en) in enumerate(zip(starts, ends), start=1):
        members = geoms[order[st:en]]
        poly = members[0] if len(members) == 1 else shapely.union_all(members)
        area = poly.area
        records.append({
            "geometry": poly,
            "scar_id": i,
            "n_pixels": max(1, int(round(area / PIXEL_AREA_M2))),
            "area_m2": area,
        })

    return gpd.GeoDataFrame(records, crs=MODIS_CRS)


def classify_scars(burn_scars_gdf, car_gdf, return_pairs=False):
    """
    Classify each burn scar by how many CAR properties it overlaps.

    Returns burn_scars_gdf with added columns:
        n_properties: number of CAR properties overlapped
        classification: 'escaped', 'contained', or 'uncovered'
    """
    if burn_scars_gdf.empty or car_gdf.empty:
        burn_scars_gdf = burn_scars_gdf.copy()
        burn_scars_gdf["n_properties"] = 0
        burn_scars_gdf["classification"] = "uncovered"
        if return_pairs:
            return burn_scars_gdf, pd.DataFrame(columns=["scar_id", "car_idx"])
        return burn_scars_gdf

    # Reproject CAR to match burn scars CRS (skip if the caller already did,
    # so the CAR spatial index is built once and reused across months)
    if car_gdf.crs == burn_scars_gdf.crs:
        car_reproj = car_gdf
    else:
        car_reproj = car_gdf.to_crs(burn_scars_gdf.crs)

    # Spatial join: for each scar, find overlapping properties
    # Pass a geometry-only frame through unchanged so a cached spatial index
    # on it is reused (subsetting would create a new frame and a new index).
    if list(car_reproj.columns) == ["geometry"]:
        car_right = car_reproj
    else:
        car_right = car_reproj[["geometry"]]
    joined = gpd.sjoin(
        burn_scars_gdf[["geometry", "scar_id"]],
        car_right,
        how="left",
        predicate="intersects",
    )

    # Count properties per scar
    prop_counts = (
        joined.groupby("scar_id")["index_right"]
        .apply(lambda x: x.notna().sum())
        .reset_index()
        .rename(columns={"index_right": "n_properties"})
    )

    result = burn_scars_gdf.merge(prop_counts, on="scar_id", how="left")
    result["n_properties"] = result["n_properties"].fillna(0).astype(int)

    result["classification"] = "uncovered"
    result.loc[result["n_properties"] == 1, "classification"] = "contained"
    result.loc[result["n_properties"] > 1, "classification"] = "escaped"

    if return_pairs:
        hit = joined[joined["index_right"].notna()]
        pos = car_reproj.index.get_indexer(hit["index_right"].astype(int))
        assert (pos >= 0).all(), "sjoin index_right not found in CAR index"
        pairs = pd.DataFrame({"scar_id": hit["scar_id"].values,
                              "car_idx": pos})
        return result, pairs
    return result


def aggregate_to_municipality(classified_scars, muni_gdf, return_overlay=False):
    """
    Intersect classified burn scars with municipality boundaries
    and aggregate to municipality-month level.

    H2 FIX: uses gpd.overlay (geometric intersection) instead of sjoin
    so that fire area is attributed proportionally to each municipality,
    not double-counted when a scar spans a boundary.

    Args:
        classified_scars: GeoDataFrame with scar_id, classification, area_m2
        muni_gdf: GeoDataFrame of municipality boundaries with 'code_muni'

    Returns DataFrame with municipality-level aggregates.
    """
    if classified_scars.empty:
        return pd.DataFrame()

    # Reproject municipalities to match scars
    muni_reproj = muni_gdf[["geometry", "code_muni"]].to_crs(classified_scars.crs)

    # Geometric intersection — each row is (scar ∩ municipality)
    # This correctly splits area when a scar spans multiple municipalities
    try:
        overlay = gpd.overlay(
            classified_scars[["geometry", "scar_id", "classification",
                              "n_pixels", "area_m2", "n_properties"]],
            muni_reproj,
            how="intersection",
        )
    except Exception as e:
        # Fallback to sjoin if overlay fails (e.g., invalid geometries)
        print(f"  WARNING: overlay failed ({e}), falling back to sjoin")
        if os.environ.get("ESCAPE_DETAIL") == "1":
            raise
        joined = gpd.sjoin(
            classified_scars[["geometry", "scar_id", "classification",
                              "n_pixels", "area_m2", "n_properties"]],
            muni_reproj,
            how="inner",
            predicate="intersects",
        )
        if joined.empty:
            return pd.DataFrame()
        # Use full scar area as fallback (the old H2-bugged behavior)
        joined["intersection_area_m2"] = joined["area_m2"]
        overlay = joined

    if overlay.empty:
        return pd.DataFrame()

    # Actual area of fire within each municipality
    overlay["intersection_area_m2"] = overlay.geometry.area

    # Aggregate by municipality
    def _agg(g):
        return pd.Series({
            "n_scars": g["scar_id"].nunique(),
            "n_escaped": g.loc[
                g["classification"] == "escaped", "scar_id"
            ].nunique(),
            "n_contained": g.loc[
                g["classification"] == "contained", "scar_id"
            ].nunique(),
            "n_uncovered": g.loc[
                g["classification"] == "uncovered", "scar_id"
            ].nunique(),
            # H2: use intersection area, not full scar area
            "area_total_km2": g["intersection_area_m2"].sum() / 1e6,
            "area_escaped_km2": g.loc[
                g["classification"] == "escaped", "intersection_area_m2"
            ].sum() / 1e6,
            "area_contained_km2": g.loc[
                g["classification"] == "contained", "intersection_area_m2"
            ].sum() / 1e6,
            "area_uncovered_km2": g.loc[
                g["classification"] == "uncovered", "intersection_area_m2"
            ].sum() / 1e6,
            # max scar area uses the FULL scar, not the intersection
            "max_scar_area_km2": g.drop_duplicates("scar_id")["area_m2"].max() / 1e6,
            "max_properties_crossed": g["n_properties"].max(),
        })

    agg = overlay.groupby("code_muni").apply(_agg).reset_index()

    agg["pct_escaped"] = np.where(
        agg["area_total_km2"] > 0,
        agg["area_escaped_km2"] / agg["area_total_km2"],
        0.0,
    )

    if return_overlay:
        return agg, overlay[["scar_id", "code_muni",
                             "intersection_area_m2"]].copy()
    return agg


# CAR attribute names: WFS (sicar_imoveis) first, portal export second.
CAR_ATTR_COLUMNS = {
    "cod_imovel": ["cod_imovel"],
    "status": ["status_imovel", "ind_status"],
    "tipo": ["tipo_imovel", "ind_tipo"],
    "created": ["dat_criacao", "dat_criaca"],
    "area_decl_ha": ["area", "num_area"],
}


def atomic_to_csv(df, path):
    """Write a CSV (gz by suffix) via a temp file + rename, so a job killed
    mid-write never leaves a truncated file that a resume would trust."""
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    comp = "gzip" if path.suffix == ".gz" else None
    df.to_csv(tmp, index=False, compression=comp)
    os.replace(tmp, path)


def scar_detail_tables(classified, car_gdf, pairs):
    """Scar-level and scar x property overlap tables (ESCAPE_DETAIL=1).

    classified: scars with scar_id, n_pixels, area_m2, n_properties,
        classification (MODIS sinusoidal CRS, which is equal-area).
    car_gdf: CAR polygons in the same CRS, with state and prop_row.
    pairs: DataFrame (scar_id, car_idx) of intersecting pairs, car_idx being
        the positional row of car_gdf.

    Returns (scars_df, overlaps_df, covered_gdf); covered_gdf holds, per
    scar, the union of its CAR overlap pieces (for coverage by municipality). overlaps_df has one row per
    scar x property with the overlap area; scars_df adds covered_m2, the
    area of the scar covered by the UNION of its properties (overlapping
    CAR claims are not double counted), so uncovered = area_m2 - covered_m2.
    """
    scars = classified[["scar_id", "n_pixels", "area_m2", "n_properties",
                        "classification"]].copy()
    cent = classified.geometry.centroid
    scars["cx"] = cent.x.values
    scars["cy"] = cent.y.values
    scars["covered_m2"] = 0.0
    if pairs.empty:
        return (scars,
                pd.DataFrame(columns=["scar_id", "state", "prop_row",
                                      "overlap_m2"]),
                gpd.GeoDataFrame({"scar_id": []}, geometry=[],
                                 crs=classified.crs))

    scar_geom = classified.set_index("scar_id").geometry
    a = scar_geom.loc[pairs["scar_id"].values].values
    b = car_gdf.geometry.values[pairs["car_idx"].values]
    # Repair only the CAR polygons that take part in a pair; GEOS
    # intersection can raise on invalid input. Classification itself is
    # unchanged (it uses the unrepaired polygons, as before).
    b = np.asarray(b, dtype=object)
    bad = ~shapely.is_valid(b)
    if bad.any():
        b[bad] = shapely.make_valid(b[bad])
    pieces = shapely.intersection(np.asarray(a, dtype=object), b)
    overlaps = pd.DataFrame({
        "scar_id": pairs["scar_id"].values,
        "state": car_gdf["state"].values[pairs["car_idx"].values],
        "prop_row": car_gdf["prop_row"].values[pairs["car_idx"].values],
        "overlap_m2": shapely.area(pieces),
    })

    covered = {}
    order = np.argsort(pairs["scar_id"].values, kind="stable")
    sid_sorted = pairs["scar_id"].values[order]
    pieces_sorted = pieces[order]
    starts = np.flatnonzero(np.r_[True, sid_sorted[1:] != sid_sorted[:-1]])
    ends = np.r_[starts[1:], len(sid_sorted)]
    covered_geom = {}
    for st, en in zip(starts, ends):
        if en - st == 1:
            covered_geom[sid_sorted[st]] = pieces_sorted[st]
        else:
            covered_geom[sid_sorted[st]] = shapely.union_all(
                pieces_sorted[st:en])
    covered = {k: shapely.area(v) for k, v in covered_geom.items()}
    scars["covered_m2"] = scars["scar_id"].map(covered).fillna(0.0)
    # Intersections where a property only touches the scar along an edge or
    # at a corner give lines/points (or GeometryCollections mixing them with
    # polygons). They have zero area, so keep only the polygonal parts and
    # drop scars left empty; gpd.overlay refuses mixed geometry types.
    cov_ids = []
    cov_geoms = []
    for sid, g in covered_geom.items():
        if g.geom_type in ("Polygon", "MultiPolygon"):
            # Already polygonal: keep as is (re-unioning changes the area by
            # GEOS rounding, ~1e-6 relative; scar 14170, 2012-08, diag job
            # 58718218).
            if not g.is_empty:
                cov_ids.append(sid)
                cov_geoms.append(g)
            continue
        parts = shapely.get_parts(g)
        polys = [p for p in parts
                 if p.geom_type in ("Polygon", "MultiPolygon") and not p.is_empty]
        if len(polys) == 0:
            continue
        if len(polys) == 1:
            cov_geoms.append(polys[0])
        else:
            # Parts of one union/intersection result don't overlap, so build
            # the MultiPolygon directly (no re-union, so no GEOS rounding).
            flat = [q for pp in polys for q in shapely.get_parts(pp)]
            cov_geoms.append(shapely.multipolygons(flat))
        cov_ids.append(sid)
    covered_gdf = gpd.GeoDataFrame(
        {"scar_id": cov_ids}, geometry=cov_geoms, crs=classified.crs)
    assert covered_gdf.geom_type.isin(["Polygon", "MultiPolygon"]).all()
    # Dropping zero-area parts must not change coverage: tolerance 1e-4
    # relative or 1 m2 absolute, whichever is larger (a pixel is ~214,659 m2),
    # so small slivers can't trip it on floating-point noise.
    kept_area = dict(zip(cov_ids, shapely.area(np.asarray(cov_geoms, dtype=object))))
    for sid, area in covered.items():
        diff = abs(kept_area.get(sid, 0.0) - area)
        assert diff <= max(1e-4 * area, 1.0), (sid, area, diff)
    return scars, overlaps, covered_gdf


def load_car_for_states(car_dir, states):
    """Load and merge CAR property boundaries for the given states.

    Searches car_dir/{state}/ for GeoPackage (.gpkg), Shapefile (.shp),
    or zipped Shapefile (.zip) files, in that priority order.
    """
    all_gdfs = []
    car_path = Path(car_dir)

    for state in states:
        state_dir = car_path / state
        if not state_dir.exists():
            continue

        gpkg_files = list(state_dir.rglob("*.gpkg"))
        shp_files = list(state_dir.rglob("*.shp"))
        zip_files = list(state_dir.rglob("*.zip"))

        loaded = False

        # One CAR file per state, or properties would be counted twice
        # (e.g. a WFS CAR_<UF>.gpkg next to a portal <UF>_AREA_IMOVEL.gpkg).
        if len(gpkg_files) > 1:
            raise ValueError(f"{len(gpkg_files)} CAR gpkg files for {state}: "
                             f"{[p.name for p in gpkg_files]}; keep one")

        for gpkg in gpkg_files:
            try:
                # Portal gpkgs also hold a non-spatial DICIONARIO table, so
                # name the property layer instead of relying on layer order.
                layer_names = [l[0] for l in pyogrio.list_layers(gpkg)]
                car_layers = [l for l in layer_names
                              if l in (f"CAR_{state}", "AREA_IMOVEL")]
                if len(car_layers) != 1:
                    raise ValueError(f"cannot pick CAR layer in {gpkg.name}: "
                                     f"{layer_names}")
                gdf = gpd.read_file(gpkg, layer=car_layers[0])
                # CAR_DROP_CANCELLED=1: drop cancelled registrations (CA).
                # WFS files include them (status_imovel); the portal export
                # (ind_status) does not, so this makes sources comparable.
                if os.environ.get("CAR_DROP_CANCELLED") == "1":
                    status_col = [c for c in ("status_imovel", "ind_status")
                                  if c in gdf.columns]
                    if len(status_col) != 1:
                        raise ValueError(f"no status column in {gpkg.name}")
                    n0 = len(gdf)
                    gdf = gdf[gdf[status_col[0]] != "CA"]
                    print(f"  {state}: dropped {n0 - len(gdf)} cancelled "
                          f"of {n0} properties")
                gdf["state"] = state
                all_gdfs.append(gdf)
                print(f"  Loaded CAR for {state}: {len(gdf)} properties ({gpkg.name})")
                loaded = True
            except Exception as e:
                # Fail loudly: a silently skipped state would mean all its
                # fires get classified as "uncovered".
                print(f"  Error loading {gpkg}: {e}")
                raise

        if not loaded:
            for shp in shp_files:
                try:
                    gdf = gpd.read_file(shp)
                    gdf["state"] = state
                    all_gdfs.append(gdf)
                    print(f"  Loaded CAR for {state}: {len(gdf)} properties ({shp.name})")
                    loaded = True
                except Exception as e:
                    print(f"  Error loading {shp}: {e}")

        if not loaded:
            for zf in zip_files:
                try:
                    gdf = gpd.read_file(f"zip://{zf}")
                    gdf["state"] = state
                    all_gdfs.append(gdf)
                    print(f"  Loaded CAR for {state} (zip): {len(gdf)} properties")
                except Exception as e:
                    print(f"  Error loading {zf}: {e}")

    if not all_gdfs:
        print("  WARNING: No CAR data loaded for any state")
        return gpd.GeoDataFrame()

    # States may come from different sources (GeoServer WFS gpkg vs portal
    # shapefile zips) with different CRS. Concatenating without reprojecting
    # would silently mislabel coordinates, so bring every state to SIRGAS 2000
    # (EPSG:4674, the WFS CRS) first and fail loudly if a CRS is missing.
    target_crs = "EPSG:4674"
    for i, g in enumerate(all_gdfs):
        if g.crs is None:
            raise ValueError(f"CAR file for state {g['state'].iloc[0]} has no CRS")
        # Keep harmonised property attributes (WFS vs portal field names) so
        # escape definitions can be rebuilt later from the scar detail files.
        # prop_row = row number within the state's file: a stable property id.
        out = g[["geometry", "state"]].copy()
        out["prop_row"] = np.arange(len(g), dtype=np.int64)
        for target, candidates in CAR_ATTR_COLUMNS.items():
            found = [c for c in candidates if c in g.columns]
            if found:
                out[target] = g[found[0]].values
            else:
                print(f"  WARNING: {g['state'].iloc[0]} CAR has no {target} "
                      f"column (looked for {candidates})")
                if (os.environ.get("ESCAPE_DETAIL") == "1"
                        and target in ("cod_imovel", "status", "created")):
                    raise ValueError(f"{target} missing for "
                                     f"{g['state'].iloc[0]} in detail mode")
                out[target] = pd.NA
        all_gdfs[i] = out.to_crs(target_crs)
    merged = pd.concat(all_gdfs, ignore_index=True)
    return gpd.GeoDataFrame(merged, geometry="geometry", crs=target_crs)


def parse_hdf_filename(hdf_path):
    """Extract year, month, tile_str from an MCD64A1 filename.
    Returns (year, month, tile_str) or None if unparseable.
    """
    basename = os.path.basename(hdf_path)
    parts = basename.split(".")

    a_code = None
    for p in parts:
        if p.startswith("A") and len(p) == 8:
            a_code = p
            break
    if a_code is None:
        return None

    year = int(a_code[1:5])
    doy = int(a_code[5:8])
    dt = datetime.strptime(f"{year}{doy:03d}", "%Y%j")
    month = dt.month

    tile_str = None
    for p in parts:
        if p.startswith("h") and "v" in p and len(p) == 6:
            tile_str = p
            break
    if tile_str is None:
        return None

    return year, month, tile_str


def process_all(mcd64_dir, car_dir, muni_shp, out_dir,
                start_year=2012, end_year=2024, sample=False):
    """
    Main processing loop.

    Restructured from per-tile to per-month processing:
      - Groups all HDF files by (year, month)
      - Vectorizes burn scars from all tiles in a month
      - Merges scars that touch across tile boundaries (H3)
      - Classifies merged scars against CAR
      - Aggregates to municipalities using intersection areas (H2)
      - Tracks failed tiles separately (H6)
      - Caches CAR data per state to avoid reloading (H8)
    """
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Load municipality boundaries
    print("Loading municipality boundaries...")
    muni_gdf = gpd.read_file(muni_shp)
    muni_col = None
    for col in ["code_muni", "CD_MUN", "CD_GEOCMU", "cod_muni", "geocodigo"]:
        if col in muni_gdf.columns:
            muni_col = col
            break
    if muni_col and muni_col != "code_muni":
        muni_gdf = muni_gdf.rename(columns={muni_col: "code_muni"})
    assert "code_muni" in muni_gdf.columns, (
        f"No municipality code column found. Columns: {list(muni_gdf.columns)}"
    )
    print(f"  {len(muni_gdf)} municipalities loaded")

    # Find all HDF files
    mcd64_path = Path(mcd64_dir)
    all_hdf = sorted(mcd64_path.rglob("*.hdf"))
    print(f"Found {len(all_hdf)} MCD64A1 files")

    if not all_hdf:
        print("ERROR: No HDF files found. Run 01_download_mcd64a1.py first.")
        sys.exit(1)

    # Group files by (year, month) — H3 requires cross-tile processing
    file_groups = defaultdict(list)
    skipped = 0
    for hdf_path in all_hdf:
        parsed = parse_hdf_filename(hdf_path)
        if parsed is None:
            skipped += 1
            continue
        year, month, tile_str = parsed
        if not sample and (year < start_year or year > end_year):
            continue
        file_groups[(year, month)].append((hdf_path, tile_str))

    if skipped:
        print(f"  Skipped {skipped} unparseable filenames")
    print(f"  {len(file_groups)} year-month groups to process")

    # H8: CAR data cache (loaded once per state, reused across months)
    car_cache = {}
    car_combined_cache = {}  # frozenset(states) -> combined CAR in MODIS CRS
    car_geom_cache = {}      # same, geometry column only (spatial index reuse)

    # ESCAPE_DETAIL=1: write scar-level detail (scar, scar x property overlap
    # areas, scar x municipality areas, CAR property attributes) so escape
    # can be redefined later without re-running, and checkpoint each month
    # under out_dir/parts/ so a requeued job resumes instead of restarting.
    # Only use with a fresh out_dir: existing parts are trusted as done.
    detail = os.environ.get("ESCAPE_DETAIL") == "1"
    if detail:
        detail_dir = out_path / "detail"
        parts_dir = out_path / "parts"
        detail_dir.mkdir(exist_ok=True)
        parts_dir.mkdir(exist_ok=True)
        print(f"  ESCAPE_DETAIL=1: detail -> {detail_dir}, parts -> {parts_dir}")
        # Run manifest: a resume must use the same code and settings, or the
        # trusted checkpoints would mix two definitions.
        import json, subprocess
        head = subprocess.run(
            ["git", "-C", str(Path(__file__).resolve().parent), "rev-parse",
             "HEAD"], capture_output=True, text=True).stdout.strip()
        manifest = {"git_head": head,
                    "CAR_DROP_CANCELLED": os.environ.get("CAR_DROP_CANCELLED"),
                    "car_dir": str(Path(car_dir).resolve()),
                    "mcd64_dir": str(Path(mcd64_dir).resolve()),
                    "start_year": start_year, "end_year": end_year,
                    "sample": bool(sample)}
        mfile = parts_dir / "manifest.json"
        if mfile.exists():
            prev = json.loads(mfile.read_text())
            if prev != manifest:
                raise RuntimeError(f"checkpoint manifest mismatch:\n{prev}\n"
                                   f"vs\n{manifest}\nuse a fresh out_dir")
            print("  resuming: manifest matches")
        else:
            mfile.write_text(json.dumps(manifest, indent=1))
        muni_modis = muni_gdf[["geometry", "code_muni"]].to_crs(MODIS_CRS)

    all_results = []
    failed_log = []  # H6: track every failed tile
    n_groups = len(file_groups)

    for gi, ((year, month), files) in enumerate(sorted(file_groups.items())):
        if detail:
            done_file = parts_dir / f"done_{year}_{month:02d}"
            if done_file.exists():
                part = parts_dir / f"muni_{year}_{month:02d}.csv"
                if part.exists():
                    all_results.append(pd.read_csv(part))
                fpart = parts_dir / f"failed_{year}_{month:02d}.csv"
                if fpart.exists():
                    failed_log.extend(pd.read_csv(fpart).to_dict("records"))
                print(f"[{gi+1}/{n_groups}] {year}-{month:02d} done earlier, "
                      f"loaded checkpoint")
                continue
        print(f"\n[{gi+1}/{n_groups}] {year}-{month:02d} ({len(files)} tiles)")

        month_scars = []
        relevant_states = set()
        month_failed_tiles = []

        # Step 1: read + vectorize all tiles for this month
        for hdf_path, tile_str in files:
            states = TILE_STATE_MAP.get(tile_str, [])
            relevant_states.update(states)

            try:
                burn_data, transform, tile = read_mcd64a1_hdf(str(hdf_path))
                scars = vectorize_burn_scars(burn_data, transform, min_pixels=1)
                if not scars.empty:
                    month_scars.append(scars)
                    print(f"  {tile_str}: {len(scars)} raw scars")
                else:
                    print(f"  {tile_str}: no burned pixels")
            except Exception as e:
                # H6: log failure instead of silently producing zeros
                month_failed_tiles.append(tile_str)
                failed_log.append({
                    "year": year, "month": month,
                    "tile": tile_str, "error": str(e),
                })
                print(f"  {tile_str}: FAILED — {e}")

        if not month_scars:
            if month_failed_tiles:
                print(f"  WARNING: {len(month_failed_tiles)} tiles failed, "
                      f"0 succeeded for {year}-{month:02d}")
            if detail and not month_failed_tiles:
                done_file.touch()  # months with failed tiles are retried
            continue

        # Step 2: merge scars across tile boundaries (H3)
        # Always run the merge, even for one tile, so every month gets the
        # same geometry handling (make_valid, snap, 8-connected scars).
        merged_scars = merge_cross_tile_scars(month_scars)
        n_before = sum(len(s) for s in month_scars)
        print(f"  Cross-tile merge: {n_before} raw -> {len(merged_scars)} merged")

        # Step 3: load CAR data (H8: cached per state)
        # Reprojected to the MODIS CRS once at load (not every month), and
        # the combined frame is reused while the state set is unchanged, so
        # its spatial index is built once instead of once per month.
        for state in sorted(relevant_states):
            if state not in car_cache:
                state_gdf = load_car_for_states(car_dir, [state])
                if not state_gdf.empty:
                    state_gdf = state_gdf.to_crs(MODIS_CRS)
                    car_cache[state] = state_gdf
                    print(f"  Cached CAR for {state}: "
                          f"{len(state_gdf)} properties")
                    if detail:
                        prop_file = detail_dir / f"car_properties_{state}.csv.gz"
                        # Rewritten on every load (atomic), never trusted.
                        props = pd.DataFrame(state_gdf.drop(columns="geometry"))
                        props["area_geom_m2"] = state_gdf.geometry.area.values
                        props["is_valid"] = state_gdf.geometry.is_valid.values
                        atomic_to_csv(props, prop_file)
                        print(f"  {state}: {(~props['is_valid']).sum()} "
                              f"invalid CAR polygons of {len(props)}")
                    # Polygons whose area is not finite (bad coordinates;
                    # 1 in MA in the Dec 2026 snapshot) can't be intersected
                    # meaningfully; drop them (still listed in the
                    # car_properties file above, with area_geom_m2 = NaN).
                    finite = np.isfinite(state_gdf.geometry.area.values)
                    if not finite.all():
                        print(f"  {state}: dropping {(~finite).sum()} CAR "
                              f"polygons with non-finite area")
                        car_cache[state] = state_gdf[finite]

        state_key = frozenset(s for s in relevant_states if s in car_cache)
        if state_key not in car_combined_cache:
            car_combined_cache.clear()
            if state_key:
                car_combined_cache[state_key] = gpd.GeoDataFrame(
                    pd.concat([car_cache[s] for s in sorted(state_key)],
                              ignore_index=True),
                    geometry="geometry", crs=MODIS_CRS)
            else:
                car_combined_cache[state_key] = gpd.GeoDataFrame()
        car_combined = car_combined_cache[state_key]
        if state_key not in car_geom_cache:
            car_geom_cache.clear()
            car_geom_cache[state_key] = (car_combined[["geometry"]]
                                         if state_key else car_combined)
        car_geom = car_geom_cache[state_key]

        # Step 4: classify scars
        if detail:
            classified, pairs = classify_scars(merged_scars, car_geom,
                                               return_pairs=True)
        else:
            classified = classify_scars(merged_scars, car_geom)

        # Step 5: aggregate to municipality (H2: intersection areas)
        if detail:
            res = aggregate_to_municipality(classified, muni_gdf,
                                            return_overlay=True)
            if isinstance(res, tuple):
                muni_agg, scar_muni = res
            else:
                muni_agg, scar_muni = res, pd.DataFrame(
                    columns=["scar_id", "code_muni", "intersection_area_m2"])
            scars_df, overlaps_df, covered_gdf = scar_detail_tables(
                classified, car_combined, pairs)
            # CAR-covered area of each scar within each municipality, so
            # uncovered = intersection_area_m2 - covered_m2 is clipped to
            # Brazil (scar area_m2 can include Bolivia, Paraguay, ...).
            if not covered_gdf.empty and not scar_muni.empty:
                cov_muni = gpd.overlay(covered_gdf, muni_modis,
                                       how="intersection")
                cov_muni["covered_m2"] = cov_muni.geometry.area
                cov_muni = (cov_muni.groupby(["scar_id", "code_muni"],
                                             as_index=False)["covered_m2"].sum())
                scar_muni = scar_muni.merge(cov_muni, on=["scar_id", "code_muni"],
                                            how="left")
            scar_muni["covered_m2"] = (scar_muni["covered_m2"].fillna(0.0)
                                       if "covered_m2" in scar_muni else 0.0)
            tag = f"{year}_{month:02d}"
            for name, df in (("scars", scars_df), ("scar_property", overlaps_df),
                             ("scar_muni", scar_muni)):
                df = df.copy()
                df["year"] = year
                df["month"] = month
                atomic_to_csv(df, detail_dir / f"{name}_{tag}.csv.gz")
            # Scar polygons (for a random-placement null that keeps shape).
            geom_out = detail_dir / f"scar_geom_{tag}.gpkg"
            geom_tmp = detail_dir / f"tmp_scar_geom_{tag}.gpkg"
            if geom_tmp.exists():
                geom_tmp.unlink()
            classified[["scar_id", "n_pixels", "geometry"]].to_file(
                geom_tmp, driver="GPKG", layer="scars")
            os.replace(geom_tmp, geom_out)
        else:
            muni_agg = aggregate_to_municipality(classified, muni_gdf)

        if not muni_agg.empty:
            muni_agg["year"] = year
            muni_agg["month"] = month
            # H6: flag months with partial tile failures
            muni_agg["n_failed_tiles"] = len(month_failed_tiles)
            all_results.append(muni_agg)
            print(f"  -> {len(muni_agg)} municipalities with fire"
                  + (f" ({len(month_failed_tiles)} tiles failed)"
                     if month_failed_tiles else ""))

        if detail:
            # Checkpoint: write the month's results, then the done marker
            # last, so a crash mid-write leaves the month to be redone.
            # Months with failed tiles get no done marker, so a resume
            # retries them rather than trusting partial results.
            if not month_failed_tiles:
                if not muni_agg.empty:
                    atomic_to_csv(muni_agg, parts_dir / f"muni_{tag}.csv")
                done_file.touch()

    if not all_results:
        print("\nNo results produced.")
        if failed_log:
            fail_file = out_path / "failed_tiles.csv"
            pd.DataFrame(failed_log).to_csv(fail_file, index=False)
            print(f"Failed tiles logged: {fail_file}")
        return

    # Combine — no cross-tile aggregation needed (H3 merge already handled it)
    final = pd.concat(all_results, ignore_index=True)

    # Recalculate pct_escaped for safety
    final["pct_escaped"] = np.where(
        final["area_total_km2"] > 0,
        final["area_escaped_km2"] / final["area_total_km2"],
        0.0,
    )

    # Save
    out_file = out_path / "fire_escape_classification_monthly.csv"
    final.to_csv(out_file, index=False)
    print(f"\nSaved {len(final)} municipality-month rows to {out_file}")

    # H6: save failure log
    if failed_log:
        fail_file = out_path / "failed_tiles.csv"
        pd.DataFrame(failed_log).to_csv(fail_file, index=False)
        print(f"Failed tiles logged: {fail_file} ({len(failed_log)} failures)")

    # Summary statistics
    print("\n--- Summary ---")
    print(f"Years: {final['year'].min()} - {final['year'].max()}")
    print(f"Municipalities with any fire: {final['code_muni'].nunique()}")
    print(f"Municipality-months: {len(final)}")
    print(f"\nClassification breakdown (across all muni-months):")
    print(f"  Mean pct_escaped:   {final['pct_escaped'].mean():.3f}")
    print(f"  Median pct_escaped: {final['pct_escaped'].median():.3f}")
    print(f"  Mean n_scars:       {final['n_scars'].mean():.1f}")
    print(f"  Mean n_escaped:     {final['n_escaped'].mean():.1f}")
    print(f"  Mean n_contained:   {final['n_contained'].mean():.1f}")
    print(f"  Mean n_uncovered:   {final['n_uncovered'].mean():.1f}")
    if any(r["n_failed_tiles"] > 0 for _, r in final.iterrows()
           if "n_failed_tiles" in final.columns):
        n_affected = (final["n_failed_tiles"] > 0).sum()
        print(f"\n  WARNING: {n_affected} muni-months had tile failures")
        print(f"  Review failed_tiles.csv before treating zeros as real")

    return final


def main():
    parser = argparse.ArgumentParser(
        description="Classify fire scars as escaped vs contained"
    )
    parser.add_argument("--mcd64_dir", default="data/mcd64a1")
    parser.add_argument("--car_dir", default="data/car")
    parser.add_argument("--muni_shp", default="data/municipios_2022.shp")
    parser.add_argument("--out_dir", default="output/escape")
    parser.add_argument("--start_year", type=int, default=2012)
    parser.add_argument("--end_year", type=int, default=2024)
    parser.add_argument("--sample", action="store_true")
    args = parser.parse_args()

    process_all(
        args.mcd64_dir, args.car_dir, args.muni_shp, args.out_dir,
        args.start_year, args.end_year, args.sample,
    )


if __name__ == "__main__":
    main()
