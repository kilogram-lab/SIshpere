"""Export the supplied Feather metadata to a local CSV for the R workflow."""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


RAW_DIR = os.environ.get("SISHERE_RAW_DIR")
if not RAW_DIR:
    raise SystemExit(
        "Set SISHERE_RAW_DIR to the folder containing metadata.feather and the two HDF5 files."
    )

PROJECT_DIR = Path(__file__).resolve().parent
RESULTS_DIR = PROJECT_DIR.parent / "03result"
INTERMEDIATE_DIR = RESULTS_DIR / "intermediate"
INPUT_PATH = Path(RAW_DIR) / "metadata.feather"
OUTPUT_PATH = INTERMEDIATE_DIR / "metadata.csv"

required = {"cell_id", "sample", "group1", "cluster", "nCount_RNA", "nFeature_RNA"}
if not INPUT_PATH.is_file():
    raise FileNotFoundError(f"Metadata file not found: {INPUT_PATH}")

metadata = pd.read_feather(INPUT_PATH)
missing = sorted(required.difference(metadata.columns))
if missing:
    raise ValueError(f"Missing required metadata columns: {missing}")
if metadata["cell_id"].isna().any() or metadata["cell_id"].duplicated().any():
    raise ValueError("cell_id must be complete and unique")
if metadata[["sample", "group1"]].isna().any().any():
    raise ValueError("sample and group1 must be complete")

INTERMEDIATE_DIR.mkdir(parents=True, exist_ok=True)
metadata.to_csv(OUTPUT_PATH, index=False, encoding="utf-8")

print(f"Read {len(metadata):,} cells and {len(metadata.columns):,} metadata columns")
print("Cells by sample and group:")
print(metadata.groupby(["sample", "group1"], observed=True).size().to_string())
print(f"Wrote {OUTPUT_PATH}")
