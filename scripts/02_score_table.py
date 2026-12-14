#!/usr/bin/env python3
"""Score an annotation table with the frozen model.

Usage:
    python scripts/02_score_table.py --input data/annotations_two_star.csv --output results/scored.csv

The input must contain the ten base annotations documented in
docs/ANNOTATIONS.md. Missingness indicators are derived automatically. No
recalibration is applied: the published operating points are used as they are.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from oncovar.model import load_model, score_table  # noqa: E402
from oncovar.operating_points import OPERATING_POINTS  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="annotation table (CSV)")
    parser.add_argument("--output", required=True, help="scored table (CSV)")
    parser.add_argument("--model", default=str(ROOT / "model" / "oncovar_frozen.joblib"))
    args = parser.parse_args()

    model, features = load_model(args.model)
    table = pd.read_csv(args.input)
    table["oncovar_score"] = score_table(model, table, features)
    for level, value in OPERATING_POINTS.items():
        table[f"escalated_{level}"] = (table["oncovar_score"] >= value).astype(int)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, index=False)
    print(f"scored {len(table)} variants -> {out}")
    for level, value in OPERATING_POINTS.items():
        print(f"  operating point {level}% = {value:.6f}; escalated {int(table[f'escalated_{level}'].sum())}")


if __name__ == "__main__":
    main()