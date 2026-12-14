#!/usr/bin/env python3
"""Recompute every operating characteristic reported in the manuscript.

Usage:
    python scripts/03_reproduce_reported_metrics.py

Reads the archived per-variant predictions and prints coverage, precision and
recall at both operating points, with Wilson intervals, for the 340-variant
two-star test set and for its AlphaMissense-complete subset. Also writes
results/reported_metrics.json for comparison against the manuscript tables.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from oncovar.metrics import coverage_precision_recall  # noqa: E402
from oncovar.model import load_model, score_table  # noqa: E402
from oncovar.operating_points import OPERATING_POINTS, escalate  # noqa: E402


def summarise(y, score, label: str) -> dict:
    y = np.asarray(y).astype(int)
    score = np.asarray(score, dtype=float)
    finite = np.isfinite(score)
    out = {"table": label, "n": int(finite.sum()), "positives": int(y[finite].sum())}
    if len(np.unique(y[finite])) == 2:
        out["auroc"] = float(roc_auc_score(y[finite], score[finite]))
        out["auprc"] = float(average_precision_score(y[finite], score[finite]))
    for level in OPERATING_POINTS:
        calls = escalate(score, level)
        out[f"operating_point_{level}"] = coverage_precision_recall(y, calls)
    return out


def main() -> None:
    table = pd.read_csv(ROOT / "results" / "test_predictions_340.csv")
    score_column = "score_v81_corrected" if "score_v81_corrected" in table.columns else "score_v81"

    model, features = load_model(ROOT / "model" / "oncovar_frozen.joblib")
    table["oncovar_score"] = score_table(model, table, features)
    drift = float(np.nanmax(np.abs(table["oncovar_score"] - table[score_column])))
    print(f"refitted model versus archived scores: max |difference| = {drift:.2e}\n")

    results = [summarise(table["y"], table[score_column], "two-star test, all 340")]

    alpha_complete = table[np.isfinite(pd.to_numeric(table["alpha"], errors="coerce"))]
    results.append(summarise(alpha_complete["y"], alpha_complete[score_column], "two-star test, AlphaMissense-complete"))

    by_gene = []
    for gene, group in table.groupby("gene"):
        if group["y"].nunique() < 2:
            continue
        row = summarise(group["y"], group[score_column], f"gene {gene}")
        row["gene"] = gene
        by_gene.append(row)
    results.extend(by_gene)

    out = ROOT / "results" / "reported_metrics.json"
    out.write_text(json.dumps(results, indent=2), encoding="utf-8")
    for row in results:
        if "operating_point_95" in row:
            p95 = row["operating_point_95"]
            print(
                f"{row['table']:<42} n={row['n']:>4} calls={p95['calls']:>4} "
                f"coverage={p95['coverage']*100:5.1f}% "
                f"precision={p95['precision']*100:5.1f}% "
                f"recall={p95['recall']*100:5.1f}%"
            )
    print(f"\nwritten {out}")


if __name__ == "__main__":
    main()