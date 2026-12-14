"""The two prespecified operating points.

Both values are fixed constants. They were specified before the gene-disjoint
test set was evaluated, and they are applied to new cohorts without
recalibration.
"""

from __future__ import annotations

import numpy as np

# Operating point that targets roughly 95% precision on the development data.
OPERATING_POINT_95 = 0.7366637733849345
# Operating point that targets roughly 98% precision on the development data.
OPERATING_POINT_98 = 0.9397659967344825

# AlphaMissense operating points used only as a comparator in the manuscript.
ALPHAMISSENSE_95 = 0.9153
ALPHAMISSENSE_98 = 0.9682

OPERATING_POINTS = {"95": OPERATING_POINT_95, "98": OPERATING_POINT_98}


def escalate(scores, level: str = "95") -> np.ndarray:
    """Return a boolean call vector at the requested operating point.

    A variant is escalated when its score reaches the operating point. Variants
    below the operating point remain variants of uncertain significance; the
    score is not a clinical interpretation in either direction.
    """
    if level not in OPERATING_POINTS:
        raise ValueError(f"level must be one of {sorted(OPERATING_POINTS)}")
    return np.asarray(scores, dtype=float) >= OPERATING_POINTS[level]