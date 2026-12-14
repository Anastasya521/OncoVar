"""The frozen OncoVar model.

A median-imputed, standardised logistic regression fitted once on the
development genes and then applied without recalibration. Fitting is
deterministic given the reference table, so the published scores can be
regenerated from the archive.
"""

from __future__ import annotations

import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .features import BASE_FEATURES, prepare_features

# Inverse regularisation strength 2.0, equivalent to C = 0.5 in releases before
# scikit-learn 1.10.
MODEL_KWARGS = dict(alpha=2.0, max_iter=5000, class_weight="balanced", random_state=42)


def build_model() -> Pipeline:
    """Return the unfitted pipeline: median imputation, scaling, logistic regression."""
    return Pipeline(
        [
            ("impute", SimpleImputer(strategy="median")),
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(**MODEL_KWARGS)),
        ]
    )


def fit_frozen_model(df: pd.DataFrame, label_column: str = "y") -> tuple[Pipeline, list[str]]:
    """Fit the frozen model on a labelled development table."""
    prepared, features = prepare_features(df)
    model = build_model()
    model.fit(prepared[features], prepared[label_column].astype(int))
    return model, features


def score_table(model: Pipeline, df: pd.DataFrame, features: list[str] | None = None) -> np.ndarray:
    """Return the OncoVar score for every row of an Annotation table."""
    prepared, derived = prepare_features(df)
    if features is None:
        features = derived
    missing = [f for f in features if f not in prepared.columns]
    if missing:
        raise ValueError(f"annotation table is missing required columns: {missing}")
    return model.predict_proba(prepared[features])[:, 1]


def save_model(model: Pipeline, features: list[str], out_dir: str | Path) -> Path:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    path = out / "oncovar_frozen.joblib"
    joblib.dump({"model": model, "features": features}, path)
    (out / "feature_list.json").write_text(
        json.dumps(
            {"n_features": len(features), "base_features": BASE_FEATURES, "features": features},
            indent=2,
        ),
        encoding="utf-8",
    )
    return path


def load_model(path: str | Path) -> tuple[Pipeline, list[str]]:
    payload = joblib.load(path)
    return payload["model"], payload["features"]