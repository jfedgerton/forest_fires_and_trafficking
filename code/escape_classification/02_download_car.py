#!/usr/bin/env python3
"""
02_download_car.py
Download CAR (Cadastro Ambiental Rural) property boundary shapefiles from SICAR.

Uses the download-car package (pip install download-car).
Downloads AREA_PROPERTY (property perimeters) for each state.

CAR coverage note: mandated by 2012 Forest Code. Coverage is thin before 2012.
Most registrations occurred 2014-2018. For our panel (2002-2024), the escape
classification is most reliable post-2014.

Usage:
  python 02_download_car.py --out_dir data/car
  python 02_download_car.py --states AC AM PA  # specific states only
  python 02_download_car.py --sample            # just Acre for testing
"""

import argparse
import os
import sys
import time
from pathlib import Path

try:
    from download_car import DownloadCar, State, Polygon
    HAS_DOWNLOAD_CAR = True
except ImportError:
    HAS_DOWNLOAD_CAR = False
    print("WARNING: download-car not installed. Install with: pip install download-car")

# All Brazilian states
ALL_STATES = [
    "AC", "AL", "AM", "AP", "BA", "CE", "DF", "ES", "GO",
    "MA", "MG", "MS", "MT", "PA", "PB", "PE", "PI", "PR",
    "RJ", "RN", "RO", "RR", "RS", "SC", "SE", "SP", "TO",
]

# Priority states (Amazon + Cerrado, where most fires and forced labor occur)
PRIORITY_STATES = ["PA", "MT", "MA", "TO", "GO", "MS", "RO", "AM", "AC", "RR", "AP"]


def download_car_data(out_dir, states=None, sample=False):
    """Download CAR property boundaries by state."""
    if not HAS_DOWNLOAD_CAR:
        print("ERROR: download-car package required. pip install download-car")
        sys.exit(1)

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    if sample:
        target_states = ["AC"]  # Acre is small, good for testing
        print("SAMPLE MODE: downloading Acre only")
    elif states:
        target_states = states
    else:
        target_states = ALL_STATES

    car = DownloadCar()
    downloaded = []
    failed = []

    for uf in target_states:
        state_dir = out_path / uf
        state_dir.mkdir(exist_ok=True)

        # Check if already downloaded
        existing = list(state_dir.glob("*.shp")) + list(state_dir.glob("*.zip"))
        if existing:
            print(f"  {uf}: already downloaded ({len(existing)} files), skipping")
            downloaded.append(uf)
            continue

        print(f"\nDownloading CAR for {uf}...")
        try:
            state_enum = getattr(State, uf)
            car.download_state(
                state=state_enum,
                polygon=Polygon.AREA_PROPERTY,
                folder=str(state_dir),
            )
            downloaded.append(uf)
            print(f"  {uf}: OK")
            # Be polite to the server
            time.sleep(5)
        except Exception as e:
            print(f"  {uf}: FAILED - {e}")
            failed.append((uf, str(e)))

    print(f"\n--- Summary ---")
    print(f"Downloaded: {len(downloaded)} states")
    if failed:
        print(f"Failed: {len(failed)} states")
        for uf, err in failed:
            print(f"  {uf}: {err}")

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
