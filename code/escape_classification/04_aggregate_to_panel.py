#!/usr/bin/env python3
"""
04_aggregate_to_panel.py
Aggregate monthly fire escape classification to quarterly and merge
with the existing panel_lag.rds.

Input:  output/escape/fire_escape_classification_monthly.csv
        (from 03_classify_fires.py)
Output: output/escape/panel_with_escape.csv
        output/escape/escape_quarterly.csv

Quarterly aggregation:
  Q1 = Jan-Mar, Q2 = Apr-Jun, Q3 = Jul-Sep, Q4 = Oct-Dec

Measures created:
  - escaped_area_km2: sum of escaped fire area in the quarter
  - contained_area_km2: sum of contained fire area
  - uncovered_area_km2: sum of uncovered area
  - total_fire_area_km2: sum across all categories
  - pct_escaped: escaped / total (quarter level)
  - n_escaped_scars: count of escaped scars
  - n_contained_scars: count of contained scars
  - n_uncovered_scars: count
  - n_total_scars: total count
  - max_scar_km2: largest individual scar in the quarter
  - max_properties_crossed: max properties crossed by any scar
  - escaped_binary: 1 if any escaped fire in quarter
  - escaped_intensive: log(1 + escaped_area_km2)

Usage:
  python 04_aggregate_to_panel.py \
      --monthly_csv output/escape/fire_escape_classification_monthly.csv \
      --panel_rds path/to/panel_lag.rds \
      --out_dir output/escape
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def month_to_quarter(month):
    """Convert month number to quarter number."""
    return (month - 1) // 3 + 1


def aggregate_to_quarterly(monthly_csv):
    """Aggregate monthly escape data to quarterly."""
    df = pd.read_csv(monthly_csv)
    print(f"Loaded {len(df)} municipality-month rows")
    print(f"  Years: {df['year'].min()}-{df['year'].max()}")
    print(f"  Municipalities: {df['code_muni'].nunique()}")

    # Add quarter
    df["quarter"] = df["month"].apply(month_to_quarter)

    # Build aggregation dict — include n_failed_tiles if present (H6)
    agg_dict = {
        "n_scars": "sum",
        "n_escaped": "sum",
        "n_contained": "sum",
        "n_uncovered": "sum",
        "area_total_km2": "sum",
        "area_escaped_km2": "sum",
        "area_contained_km2": "sum",
        "area_uncovered_km2": "sum",
        "max_scar_area_km2": "max",
        "max_properties_crossed": "max",
    }
    if "n_failed_tiles" in df.columns:
        agg_dict["n_failed_tiles"] = "sum"

    # Aggregate to quarter
    quarterly = (
        df.groupby(["code_muni", "year", "quarter"])
        .agg(agg_dict)
        .reset_index()
    )

    # Recalculate pct_escaped at quarterly level
    quarterly["pct_escaped"] = np.where(
        quarterly["area_total_km2"] > 0,
        quarterly["area_escaped_km2"] / quarterly["area_total_km2"],
        0.0,
    )

    # Binary and intensive margin
    quarterly["escaped_binary"] = (quarterly["n_escaped"] > 0).astype(int)
    quarterly["escaped_intensive"] = np.log1p(quarterly["area_escaped_km2"])
    quarterly["contained_binary"] = (quarterly["n_contained"] > 0).astype(int)

    # Rename for clarity when merging with panel
    quarterly = quarterly.rename(columns={
        "n_scars": "n_total_scars",
        "n_escaped": "n_escaped_scars",
        "n_contained": "n_contained_scars",
        "n_uncovered": "n_uncovered_scars",
        "area_total_km2": "total_fire_area_km2",
        "area_escaped_km2": "escaped_area_km2",
        "area_contained_km2": "contained_area_km2",
        "area_uncovered_km2": "uncovered_area_km2",
        "max_scar_area_km2": "max_scar_km2",
    })

    print(f"\nQuarterly aggregation: {len(quarterly)} municipality-quarter rows")
    return quarterly


def merge_with_panel(quarterly, panel_path, out_dir):
    """Merge quarterly escape data with the existing panel."""
    out_path = Path(out_dir)

    # Try reading .rds file
    if panel_path.endswith(".rds"):
        try:
            import pyreadr
            panel = pyreadr.read_r(panel_path)
            # pyreadr returns a dict of DataFrames
            panel = list(panel.values())[0]
            print(f"Loaded panel from RDS: {len(panel)} rows")
        except ImportError:
            print("WARNING: pyreadr not installed. Cannot read .rds file.")
            print("Install with: pip install pyreadr")
            print("Saving quarterly escape data only (no panel merge).")
            quarterly.to_csv(out_path / "escape_quarterly.csv", index=False)
            return quarterly
    elif panel_path.endswith(".csv"):
        panel = pd.read_csv(panel_path)
        print(f"Loaded panel from CSV: {len(panel)} rows")
    else:
        print(f"Unsupported panel format: {panel_path}")
        quarterly.to_csv(out_path / "escape_quarterly.csv", index=False)
        return quarterly

    # Identify municipality code column in panel
    muni_col = None
    for col in ["muni", "code_muni", "CD_MUN", "cod_muni", "geocodigo", "muniq"]:
        if col in panel.columns:
            muni_col = col
            break

    if muni_col is None:
        print(f"WARNING: Cannot find municipality column in panel.")
        print(f"Panel columns: {list(panel.columns)[:20]}")
        quarterly.to_csv(out_path / "escape_quarterly.csv", index=False)
        return quarterly

    # Check if panel has year/quarter columns
    if "year" not in panel.columns or "quarter" not in panel.columns:
        print(f"WARNING: Panel missing year/quarter. Columns: {list(panel.columns)[:20]}")
        quarterly.to_csv(out_path / "escape_quarterly.csv", index=False)
        return quarterly

    print(f"Merging on {muni_col}, year, quarter...")

    # Ensure consistent types for merge keys
    panel[muni_col] = panel[muni_col].astype(str)
    quarterly["code_muni"] = quarterly["code_muni"].astype(str)

    # H7 FIX: validate municipality code lengths — never truncate
    panel_muni_len = panel[muni_col].str.len().mode().iloc[0]
    quarterly_muni_len = quarterly["code_muni"].str.len().mode().iloc[0]

    if panel_muni_len != quarterly_muni_len:
        # Show diagnostic information instead of silently truncating
        panel_sample = panel[muni_col].dropna().head(5).tolist()
        escape_sample = quarterly["code_muni"].dropna().head(5).tolist()
        msg = (
            f"FATAL: Municipality code length mismatch — "
            f"panel '{muni_col}' has {panel_muni_len}-digit codes "
            f"(e.g. {panel_sample}), "
            f"escape data has {quarterly_muni_len}-digit codes "
            f"(e.g. {escape_sample}). "
            f"Fix the source data or add an explicit crosswalk. "
            f"Truncation would silently corrupt the join."
        )
        print(f"ERROR: {msg}")
        # Save quarterly anyway so it's not lost
        quarterly.to_csv(out_path / "escape_quarterly.csv", index=False)
        raise ValueError(msg)

    print(f"  Code lengths match: {panel_muni_len} digits")

    # Merge
    merged = panel.merge(
        quarterly,
        left_on=[muni_col, "year", "quarter"],
        right_on=["code_muni", "year", "quarter"],
        how="left",
    )

    # H7: validate merge quality — flag suspiciously low match rates
    fire_cols = [c for c in quarterly.columns if c not in ["code_muni", "year", "quarter"]]
    n_panel = len(panel)
    n_escape = len(quarterly)
    # Count panel rows that got escape data (any non-null fire column)
    if fire_cols and fire_cols[0] in merged.columns:
        n_matched = merged[fire_cols[0]].notna().sum()
    else:
        n_matched = 0
    # Count escape rows that found a panel match
    escape_munis = set(quarterly["code_muni"].unique())
    panel_munis = set(panel[muni_col].unique())
    escape_unmatched = escape_munis - panel_munis
    match_rate = 1.0 - len(escape_unmatched) / max(len(escape_munis), 1)

    if match_rate < 0.5:
        print(f"  WARNING: only {match_rate:.1%} of escape municipalities "
              f"matched the panel ({len(escape_unmatched)} unmatched). "
              f"Check municipality code definitions.")
    elif match_rate < 0.9:
        print(f"  NOTICE: {match_rate:.1%} of escape municipalities matched "
              f"the panel ({len(escape_unmatched)} unmatched).")

    # Fill NAs for municipalities with no fire in that quarter
    for col in fire_cols:
        if col in merged.columns:
            if "binary" in col:
                merged[col] = merged[col].fillna(0).astype(int)
            elif "pct" in col:
                merged[col] = merged[col].fillna(0.0)
            elif col.startswith("n_"):
                merged[col] = merged[col].fillna(0).astype(int)
            else:
                merged[col] = merged[col].fillna(0.0)

    # Drop redundant merge key
    if "code_muni" in merged.columns and muni_col != "code_muni":
        merged = merged.drop(columns=["code_muni"])

    # Save
    merged_file = out_path / "panel_with_escape.csv"
    merged.to_csv(merged_file, index=False)
    print(f"Saved merged panel: {len(merged)} rows -> {merged_file}")

    # Merge statistics
    print(f"\nMerge statistics:")
    print(f"  Panel rows: {n_panel}")
    print(f"  Escape quarterly rows: {n_escape}")
    print(f"  Merged rows: {len(merged)}")
    print(f"  Panel rows with any fire: {n_matched}")
    print(f"  Escape muni match rate: {match_rate:.1%}")
    print(f"  Rows with escaped fire: {(merged['escaped_binary'] > 0).sum()}")
    if escape_unmatched:
        sample = sorted(escape_unmatched)[:10]
        print(f"  Unmatched escape munis (first 10): {sample}")

    return merged


def main():
    parser = argparse.ArgumentParser(
        description="Aggregate escape classification to quarterly panel"
    )
    parser.add_argument(
        "--monthly_csv",
        default="output/escape/fire_escape_classification_monthly.csv",
    )
    parser.add_argument(
        "--panel_rds",
        default=None,
        help="Path to panel_lag.rds or panel_lag.csv (optional)"
    )
    parser.add_argument("--out_dir", default="output/escape")
    args = parser.parse_args()

    out_path = Path(args.out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Step 1: Aggregate monthly to quarterly
    quarterly = aggregate_to_quarterly(args.monthly_csv)
    quarterly.to_csv(out_path / "escape_quarterly.csv", index=False)
    print(f"Saved quarterly escape data to {out_path / 'escape_quarterly.csv'}")

    # Step 2: Merge with panel if provided
    if args.panel_rds:
        merge_with_panel(quarterly, args.panel_rds, args.out_dir)

    # Step 3: Summary statistics
    print("\n=== Quarterly Escape Summary ===")
    print(f"Municipality-quarters: {len(quarterly)}")
    print(f"Unique municipalities: {quarterly['code_muni'].nunique()}")
    print(f"Year range: {quarterly['year'].min()}-{quarterly['year'].max()}")
    print(f"\nEscaped fires:")
    print(f"  Quarters with any escaped fire: {quarterly['escaped_binary'].sum()}")
    print(f"  Mean escaped area (km2): {quarterly['escaped_area_km2'].mean():.2f}")
    print(f"  Mean pct_escaped: {quarterly['pct_escaped'].mean():.3f}")
    print(f"  Max properties crossed: {quarterly['max_properties_crossed'].max()}")
    print(f"\nContained fires:")
    print(f"  Quarters with any contained fire: {quarterly['contained_binary'].sum()}")
    print(f"  Mean contained area (km2): {quarterly['contained_area_km2'].mean():.2f}")


if __name__ == "__main__":
    main()
