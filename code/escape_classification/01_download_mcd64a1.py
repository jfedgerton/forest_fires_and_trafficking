#!/usr/bin/env python3
"""
01_download_mcd64a1.py
Download MCD64A1 monthly burned-area HDF-EOS2 (HDF4) granules for Brazil.

Brazil MODIS sinusoidal tiles:
  h10v08, h10v09, h10v10,
  h11v08, h11v09, h11v10,
  h12v08, h12v09, h12v10, h12v11,
  h13v08, h13v09, h13v10, h13v11, h13v12,
  h14v09, h14v10, h14v11

Uses earthaccess for NASA Earthdata authentication and download.
Each HDF4 file is ~1-5 MB; total for 2002-2024 is ~5-25 GB.

Usage:
  python 01_download_mcd64a1.py --start_year 2012 --end_year 2024 --out_dir data/mcd64a1
  python 01_download_mcd64a1.py --sample  # just one tile, one month for testing
"""

import argparse
import os
import sys
from pathlib import Path

import earthaccess


BRAZIL_TILES = [
    "h10v08", "h10v09", "h10v10",
    "h11v08", "h11v09", "h11v10",
    "h12v08", "h12v09", "h12v10", "h12v11",
    "h13v08", "h13v09", "h13v10", "h13v11", "h13v12",
    "h14v09", "h14v10", "h14v11",
]

# Bounding box for Brazil (approximate, used for spatial search)
BRAZIL_BBOX = (-74.0, -34.0, -34.0, 6.0)  # (west, south, east, north)


def download_mcd64a1(out_dir, start_year=2012, end_year=2024, sample=False):
    """Download MCD64A1 granules for Brazil."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Authenticate with NASA Earthdata
    auth = earthaccess.login(strategy="environment")
    if not auth:
        # Try interactive if env vars not set
        print("No EARTHDATA credentials in environment. Trying interactive login...")
        auth = earthaccess.login(strategy="interactive")

    if sample:
        years = [2020]
        months = [(7, 7)]  # July only (peak fire season)
        print("SAMPLE MODE: downloading 1 month (July 2020) only")
    else:
        years = range(start_year, end_year + 1)
        months = [(1, 12)]

    total_downloaded = 0

    for year in years:
        for m_start, m_end in months:
            date_start = f"{year}-{m_start:02d}-01"
            if m_end == 12:
                date_end = f"{year}-12-31"
            else:
                import calendar
                last_day = calendar.monthrange(year, m_end)[1]
                date_end = f"{year}-{m_end:02d}-{last_day:02d}"

            print(f"\nSearching MCD64A1 for {date_start} to {date_end}...")

            results = earthaccess.search_data(
                short_name="MCD64A1",
                version="061",
                temporal=(date_start, date_end),
                bounding_box=BRAZIL_BBOX,
            )

            if not results:
                print(f"  No results found for {year}")
                continue

            # Filter to Brazil tiles only
            brazil_results = []
            for r in results:
                # Check if the granule's tile is in our Brazil list
                # The granule ID contains the tile info like h13v09
                granule_id = str(r)
                for tile in BRAZIL_TILES:
                    if tile in granule_id.lower() or tile.upper() in granule_id:
                        brazil_results.append(r)
                        break

            if not brazil_results:
                # If tile filtering didn't work, use all results from bbox
                brazil_results = results

            print(f"  Found {len(brazil_results)} granules for Brazil tiles")

            # Download
            year_dir = out_path / str(year)
            year_dir.mkdir(exist_ok=True)

            downloaded = earthaccess.download(brazil_results, str(year_dir))
            total_downloaded += len(downloaded)
            print(f"  Downloaded {len(downloaded)} files to {year_dir}")

    print(f"\nTotal downloaded: {total_downloaded} granules")
    return total_downloaded


def main():
    parser = argparse.ArgumentParser(description="Download MCD64A1 for Brazil")
    parser.add_argument("--out_dir", default="data/mcd64a1",
                        help="Output directory")
    parser.add_argument("--start_year", type=int, default=2012)
    parser.add_argument("--end_year", type=int, default=2024)
    parser.add_argument("--sample", action="store_true",
                        help="Download just one tile/month for testing")
    args = parser.parse_args()

    download_mcd64a1(args.out_dir, args.start_year, args.end_year, args.sample)


if __name__ == "__main__":
    main()
