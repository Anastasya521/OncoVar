#!/usr/bin/env python3
"""Fit the frozen model on the development genes and write model artefacts.

Usage:
    python scripts/01_fit_frozen_model.py

Inputs (data/):
    annotations_two_star.csv   variant identity, labels and AlphaMissense scores
    dbnsfp_fields.csv          dbNSFP fields merged on the variant key

Outputs (model/):
    oncovar_frozen.joblib      fitted pipeline plus the feature list
    feature_list.json          the fifteen columns used by the model
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from oncovar.features import load_annotation_table  # noqa: E402
from oncovar.model import fit_frozen_model, save_model  # noqa: E402
from oncovar.operating_points import OPERATING_POINTS  # noqa: E402


def main() -> None:
    table = load_annotation_table(
        ROOT / "data" / "annotations_two_star.csv",
        ROOT / "data" / "dbnsfp_fields.csv",
    )
    development = table[table["subset"] == "seen_gene"].copy()
    model, features = fit_frozen_model(development)
    path = save_model(model, features, ROOT / "model")
    summary = {
        "development_rows": int(len(development)),
        "development_positives": int(development["y"].sum()),
        "n_features": len(features),
        "operating_points": OPERATING_POINTS,
        "model_file": path.name,
    }
    (ROOT / "model" / "fit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()