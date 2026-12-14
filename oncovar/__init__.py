"""OncoVar: prespecified operating points for missense variant triage.

The package exposes the frozen model, the prespecified operating points and the
scoring utilities used in the accompanying manuscript. It does not claim
clinical validation, clinical utility or superiority to AlphaMissense.
"""

from .features import BASE_FEATURES, add_missing_flags, prepare_features
from .model import build_model, fit_frozen_model, score_table
from .operating_points import OPERATING_POINTS, escalate
from .metrics import coverage_precision_recall, wilson_interval

__all__ = [
    "BASE_FEATURES",
    "add_missing_flags",
    "prepare_features",
    "build_model",
    "fit_frozen_model",
    "score_table",
    "OPERATING_POINTS",
    "escalate",
    "coverage_precision_recall",
    "wilson_interval",
]
__version__ = "8.4"