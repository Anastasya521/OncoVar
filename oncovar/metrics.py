"""Coverage, precision and recall with Wilson intervals.

Coverage is the proportion of variants receiving a call. Precision is the
proportion of called variants that are pathogenic or likely pathogenic. Recall
is the proportion of pathogenic or likely pathogenic variants that are called.
"""

from __future__ import annotations

import math

import numpy as np


def wilson_interval(successes: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if total == 0:
        return (float("nan"), float("nan"))
    p = successes / total
    denominator = 1 + z**2 / total
    centre = (p + z**2 / (2 * total)) / denominator
    half = z * math.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denominator
    return (max(0.0, centre - half), min(1.0, centre + half))


def coverage_precision_recall(y, calls) -> dict:
    """Return counts and operating characteristics for a call vector."""
    y = np.asarray(y).astype(int)
    calls = np.asarray(calls).astype(bool)
    total = len(y)
    positives = int(y.sum())
    n_calls = int(calls.sum())
    true_positive = int((calls & (y == 1)).sum())
    false_positive = n_calls - true_positive
    false_negative = positives - true_positive
    precision_low, precision_high = wilson_interval(true_positive, n_calls)
    recall_low, recall_high = wilson_interval(true_positive, positives)
    return {
        "n": total,
        "positives": positives,
        "calls": n_calls,
        "coverage": n_calls / total if total else float("nan"),
        "precision": true_positive / n_calls if n_calls else float("nan"),
        "precision_low": precision_low,
        "precision_high": precision_high,
        "recall": true_positive / positives if positives else float("nan"),
        "recall_low": recall_low,
        "recall_high": recall_high,
        "true_positive": true_positive,
        "false_positive": false_positive,
        "false_negative": false_negative,
        "true_negative": total - true_positive - false_positive - false_negative,
    }