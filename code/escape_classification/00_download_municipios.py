#!/usr/bin/env python3
"""
00_download_municipios.py
Download Brazilian municipality boundary shapefiles from IBGE.

Uses the geobr package or direct IBGE download.
Needed by 03_classify_fires.py for spatial aggregation.

Usage:
  python 00_download_municipios.py --out_dir data
"""

import argparse
import os
import sys
import zipfile
from pathlib import Path

import geopandas as gpd


def download_municipios(out_dir, year=2022):
    """Download municipality boundaries from IBGE via geobr or direct URL."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    out_file = out_path / f"municipios_{year}.gpkg"
    if out_file.exists():
        print(f"Municipality boundaries already exist: {out_file}")
        return str(out_file)

    # Try geobr first
    try:
        import geobr
        print(f"Downloading municipality boundaries for {year} via geobr...")
        muni = geobr.read_municipality(year=year)
        muni.to_file(str(out_file), driver="GPKG")
        print(f"Saved {len(muni)} municipalities to {out_file}")
        return str(out_file)
    except ImportError:
        print("geobr not installed, trying direct IBGE download...")
    except Exception as e:
        print(f"geobr failed: {e}, trying direct IBGE download...")

    # Direct download from IBGE
    import urllib.request

    # IBGE FTP/HTTPS for municipal meshes
    url = (
        f"https://geoftp.ibge.gov.br/organizacao_do_territorio/"
        f"malhas_territoriais/malhas_municipais/municipio_{year}/"
        f"Brasil/BR/BR_Municipios_{year}.zip"
    )

    zip_path = out_path / f"BR_Municipios_{year}.zip"
    print(f"Downloading from {url}...")

    try:
        urllib.request.urlretrieve(url, str(zip_path))
    except Exception as e:
        # Try alternative URL patterns
        alt_urls = [
            f"https://geoftp.ibge.gov.br/organizacao_do_territorio/"
            f"malhas_territoriais/malhas_municipais/municipio_{year}/"
            f"Brasil/BR/br_municipios_{year}.zip",
            f"https://geoftp.ibge.gov.br/organizacao_do_territorio/"
            f"malhas_territoriais/malhas_municipais/municipio_{year}/"
            f"Brasil/BR_Municipios_{year}.zip",
        ]
        downloaded = False
        for alt_url in alt_urls:
            try:
                urllib.request.urlretrieve(alt_url, str(zip_path))
                downloaded = True
                break
            except Exception:
                continue

        if not downloaded:
            print(f"ERROR: Could not download municipality boundaries.")
            print(f"Install geobr: pip install geobr")
            print(f"Or download manually from IBGE.")
            sys.exit(1)

    # Extract
    extract_dir = out_path / f"municipios_{year}_shp"
    extract_dir.mkdir(exist_ok=True)
    with zipfile.ZipFile(str(zip_path), "r") as z:
        z.extractall(str(extract_dir))

    # Find shapefile
    shp_files = list(extract_dir.rglob("*.shp"))
    if not shp_files:
        print("ERROR: No shapefile found in downloaded archive")
        sys.exit(1)

    # Convert to GeoPackage for faster loading
    muni = gpd.read_file(str(shp_files[0]))
    muni.to_file(str(out_file), driver="GPKG")
    print(f"Saved {len(muni)} municipalities to {out_file}")

    # Clean up zip
    os.remove(str(zip_path))

    return str(out_file)


def main():
    parser = argparse.ArgumentParser(
        description="Download Brazilian municipality boundaries"
    )
    parser.add_argument("--out_dir", default="data")
    parser.add_argument("--year", type=int, default=2022)
    args = parser.parse_args()

    download_municipios(args.out_dir, args.year)


if __name__ == "__main__":
    main()
