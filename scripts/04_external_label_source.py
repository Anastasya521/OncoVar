#!/usr/bin/env python3
"""Score the ENIGMA-classified BRCA1/BRCA2 cohort and report transfer.

Usage:
    python scripts/04_external_label_source.py

The cohort is a label-source-disjoint set of 372 single-amino-acid
substitutions curated by the ClinGen ENIGMA expert panel (BRCA Exchange release
76). The frozen model and both operating points are applied without
recalibration. AlphaMissense is scored as a comparator at its own 0.9153 and
0.9682 operating points.

The cohort is label-source-disjoint but not predictor-independent: AlphaMissense
is one of the model inputs and was trained on ClinVar assertions, and ENIGMA
classifications are deposited in ClinVar. Precision in this cohort is therefore
an upper bound, not an estimate of prospective performance.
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
from oncovar.operating_points import ALPHAMISSENSE_95, ALPHAMISSENSE_98, OPERATING_POINTS, escalate  # noqa: E402


def main() -> None:
    model, features = load_model(ROOT / "model" / "oncovar_frozen.joblib")
    cohort = pd.read_csv(ROOT / "results" / "enigma_cohort_372.csv")
    cohort["oncovar_score"] = score_table(model, cohort, features)

    if "score" in cohort.columns:
        drift = float(np.nanmax(np.abs(cohort["oncovar_score"] - cohort["score"])))
        print(f"reproducibility check against archived scores: max |difference| = {drift:.2e}")

    y = cohort["y"].astype(int).to_numpy()
    report = {"n": int(len(cohort)), "positives": int(y.sum()), "operating_points": {}}
    for level, value in OPERATING_POINTS.items():
        report["operating_points"][level] = coverage_precision_recall(y, escalate(cohort["oncovar_score"], level))
        report["operating_points"][level]["value"] = value

    alpha = pd.to_numeric(cohort["alpha"], errors="coerce").to_numpy()
    finite = np.isfinite(alpha)
    report["discrimination"] = {
        "oncovar_auroc": float(roc_auc_score(y, cohort["oncovar_score"])),
        "oncovar_auprc": float(average_precision_score(y, cohort["oncovar_score"])),
        "alphamissense_auroc": float(roc_auc_score(y[finite], alpha[finite])),
        "alphamissense_auprc": float(average_precision_score(y[finite], alpha[finite])),
        "alphamissense_scored": int(finite.sum()),
    }
    report["alphamissense"] = {
        "95": coverage_precision_recall(y, alpha >= ALPHAMISSENSE_95),
        "98": coverage_precision_recall(y, alpha >= ALPHAMISSENSE_98),
    }
    report["by_gene"] = {}
    for gene, group in cohort.groupby("gene"):
        report["by_gene"][gene] = {
            level: coverage_precision_recall(group["y"], escalate(group["oncovar_score"], level))
            for level in OPERATING_POINTS
        }

    out = ROOT / "results" / "enigma_recomputed.json"
    out.write_text(json.dumps(report, indent=2), encoding="utf-8")
    for level in OPERATING_POINTS:
        row = report["operating_points"][level]
        print(
            f"operating point {level}%: {row['calls']} calls, coverage {row['coverage']*100:.1f}%, "
            f"precision {row['precision']*100:.1f}% ({row['precision_low']*100:.1f}-{row['precision_high']*100:.1f}), "
            f"recall {row['recall']*100:.1f}%"
        )
    print(f"written {out}")


if __name__ == "__main__":
    main()