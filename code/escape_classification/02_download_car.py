"""
Step 02: Download CAR (Cadastro Ambiental Rural) property boundaries.

Primary source: GeoServer WFS at geoserver.car.gov.br (no CAPTCHA, public API).
Fallback: SICAR consultation portal via download-car package (requires DNS for
consultapublica.car.gov.br).

Each state's properties are saved as a GeoPackage in data/car/{STATE}/.
The WFS layer pattern is sicar:sicar_imoveis_{state_lower}.

Usage:
  python 02_download_car.py --out_dir data/car
  python 02_download_car.py --states AC AM PA  # specific states only
  python 02_download_car.py --sample            # just Acre for testing
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path
from urllib.parse import urlencode

import geopandas as gpd
import pandas as pd
import requests

try:
    from download_car import DownloadCar, State, Polygon
    HAS_DOWNLOAD_CAR = True
except ImportError:
    HAS_DOWNLOAD_CAR = False

# GeoServer WFS endpoint
WFS_BASE = "https://geoserver.car.gov.br/geoserver/sicar/wfs"
WFS_PAGE_SIZE = 5000  # features per request

# All Brazilian states
ALL_STATES = [
    "AC", "AL", "AM", "AP", "BA", "CE", "DF", "ES", "GO",
    "MA", "MG", "MT", "PA", "PB", "PE", "PI", "PR",
    "RJ", "RN", "RO", "RR", "RS", "SC", "SE", "SP", "TO",
]

# Priority states (Amazon + Cerrado, where most fires and forced labor occur)
PRIORITY_STATES = ["PA", "MT", "MA", "TO", "GO", "MS", "RO", "AM", "AC", "RR", "AP"]


def download_state_wfs(state_code, out_dir, timeout=120):
    """Download CAR properties for one state via GeoServer WFS with pagination."""
    layer = f"sicar:sicar_imoveis_{state_code.lower()}"
    state_dir = Path(out_dir) / state_code
    state_dir.mkdir(parents=True, exist_ok=True)
    out_file = state_dir / f"CAR_{state_code}.gpkg"

    if out_file.exists() and out_file.stat().st_size > 0:
        existing = gpd.read_file(out_file, rows=1)
        if len(existing) > 0:
            print(f"  {state_code}: already downloaded ({out_file}), skipping")
            return True

    # First, get total feature count
    params = {
        "service": "WFS",
        "version": "2.0.0",
        "request": "GetFeature",
        "typeName": layer,
        "count": 1,
        "outputFormat": "application/json",
    }
    try:
        resp = requests.get(WFS_BASE, params=params, timeout=timeout)
        resp.raise_for_status()
        data = resp.json()
        total = data.get("totalFeatures", 0)
        if total == 0:
            print(f"  {state_code}: no features found on WFS")
            return False
        print(f"  {state_code}: {total:,} features to download via WFS")
    except Exception as e:
        print(f"  {state_code}: WFS probe failed - {e}")
        return False

    # Paginated download
    all_gdfs = []
    start = 0
    page = 0
    while start < total:
        page += 1
        params = {
            "service": "WFS",
            "version": "2.0.0",
            "request": "GetFeature",
            "typeName": layer,
            "startIndex": start,
            "count": WFS_PAGE_SIZE,
            "outputFormat": "application/json",
        }

        for attempt in range(5):
            try:
                resp = requests.get(WFS_BASE, params=params, timeout=timeout)
                resp.raise_for_status()
                break
            except Exception as e:
                wait = min(2 ** attempt * 10, 120)
                print(f"    page {page} attempt {attempt+1} failed: {e}")
                if attempt < 4:
                    print(f"    retrying in {wait}s...")
                    time.sleep(wait)
                else:
                    print(f"  {state_code}: giving up after 5 attempts on page {page}")
                    return False

        gdf = gpd.GeoDataFrame.from_features(resp.json()["features"], crs="EPSG:4674")
        all_gdfs.append(gdf)
        n_fetched = len(gdf)
        start += n_fetched
        pct = min(100, start / total * 100)
        print(f"    page {page}: {n_fetched} features ({pct:.0f}%)")

        # Be polite to the server
        time.sleep(1)

        # If fewer than page size returned, we're done
        if n_fetched < WFS_PAGE_SIZE:
            break

    # Concatenate and save
    result = pd.concat(all_gdfs, ignore_index=True)
    result = gpd.GeoDataFrame(result, geometry="geometry", crs="EPSG:4674")
    result.to_file(out_file, driver="GPKG")
    print(f"  {state_code}: saved {len(result):,} features to {out_file}")
    return True


def download_state_sicar(state_code, out_dir, max_retries=10, base_wait=60):
    """Fallback: download via SICAR consultation portal with retry logic."""
    if not HAS_DOWNLOAD_CAR:
        print(f"  {state_code}: download-car package not installed, cannot use SICAR fallback")
        return False

    state_dir = Path(out_dir) / state_code
    state_dir.mkdir(parents=True, exist_ok=True)

    for attempt in range(max_retries):
        try:
            car = DownloadCar()
            state_enum = getattr(State, state_code)
            car.download_state(
                state=state_enum,
                polygon=Polygon.AREA_PROPERTY,
                folder=str(state_dir),
            )
            print(f"  {state_code}: OK (SICAR)")
            return True
        except Exception as e:
            wait = min(base_wait * (2 ** attempt), 3600)  # max 1 hour
            print(f"  {state_code}: SICAR attempt {attempt+1}/{max_retries} failed - {e}")
            if attempt < max_retries - 1:
                print(f"    retrying in {wait}s...")
                time.sleep(wait)

    print(f"  {state_code}: SICAR exhausted all {max_retries} retries")
    return False


def download_car_data(out_dir, states=None, sample=False):
    """Download CAR property boundaries by state.

    Strategy: try GeoServer WFS first (faster, no CAPTCHA).
    If WFS fails, fall back to SICAR portal with exponential backoff.
    """
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    if sample:
        target_states = ["AC"]
        print("Sample mode: downloading Acre only")
    elif states:
        target_states = [s.upper() for s in states]
    else:
        target_states = PRIORITY_STATES
        print(f"Downloading {len(target_states)} priority states")

    downloaded = []
    failed = []

    for uf in target_states:
        print(f"\nDownloading CAR for {uf}...")

        # Try WFS first
        if download_state_wfs(uf, out_dir):
            downloaded.append(uf)
            continue

        # Fall back to SICAR
        print(f"  {uf}: WFS failed, trying SICAR fallback...")
        if download_state_sicar(uf, out_dir):
            downloaded.append(uf)
        else:
            failed.append(uf)

    print(f"\n--- Summary ---")
    print(f"Downloaded: {len(downloaded)} states")
    if failed:
        print(f"Failed: {len(failed)} states")
        for uf in failed:
            print(f"  {uf}")

    return downloaded, failed


def main():
    parser = argparse.ArgumentParser(description="Download CAR property boundaries")
    parser.add_argument("--out_dir", default="data/car",
                        help="Output directory")
    parser.add_argument("--states", nargs="+", default=None,
                        help="Specific states to download (e.g., PA MT MA)")
    parser.add_argument("--sample", action="store_true",
                        help="Download just Acre for testing")
    args = parser.parse_args()

    download_car_data(args.out_dir, args.states, args.sample)


if __name__ == "__main__":
    main()
