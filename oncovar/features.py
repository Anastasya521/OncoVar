"""Feature definitions for the frozen model.

Ten base annotations plus one missingness indicator for any base annotation that
has a missing value in the reference table; the frozen model uses fifteen
columns in total (ten base + five indicators: alpha, cadd, log_af, hom_count and
protein_pos_frac).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

BASE_FEATURES = [
    "alpha",
    "cadd",
    "log_af",
    "af_missing",
    "gnomad_absent",
    "hom_count",
    "protein_pos_frac",
    "role_both",
    "role_tsg",
    "role_oncogene",
]


def add_missing_flags(df: pd.DataFrame, columns: list[str] | None = None) -> pd.DataFrame:
    """Add one 0/1 indicator per column that has at least one missing value."""
    columns = columns or BASE_FEATURES
    out = df.copy()
    for column in columns:
        if out[column].isna().any():
            out[f"{column}_missing"] = out[column].isna().astype(int)
    return out


def prepare_features(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Derive the analysis columns and return the table with the feature list.

    Derived columns follow the manuscript: a log10 allele frequency, a flag for
    an allele frequency that is missing rather than zero, three gene-role
    indicators, and missingness indicators.
    """
    out = df.copy()
    for column in (
        "alpha", "cadd", "af_global", "af_eas", "hom_count", "protein_pos_frac"
    ):
        if column in out.columns:
            out[column] = pd.to_numeric(out[column], errors="coerce")
    if "gnomad_absent" in out.columns:
        out["gnomad_absent"] = out["gnomad_absent"].fillna(0).astype(int)
    if "af_missing" not in out.columns:
        out["af_missing"] = out["af_global"].isna().astype(int)
    out["log_af"] = np.log10(out["af_global"].clip(lower=1e-8)).where(out["af_global"].notna())
    if "gene_role" in out.columns:
        out["role_both"] = (out["gene_role"] == "both").astype(int)
        out["role_tsg"] = (out["gene_role"] == "tsg").astype(int)
        out["role_oncogene"] = (out["gene_role"] == "oncogene").astype(int)
    out = add_missing_flags(out, BASE_FEATURES)
    features = BASE_FEATURES + [f"{c}_missing" for c in BASE_FEATURES if f"{c}_missing" in out.columns]
    return out, features


def load_annotation_table(predictions_csv: str, dbnsfp_csv: str) -> pd.DataFrame:
    """Load the reference annotation table used to fit the frozen model.

    ``predictions_csv`` supplies variant identity, labels and the pre-computed
    AlphaMissense/ESM-1b/EVE scores; ``dbnsfp_csv`` supplies the dbNSFP fields.
    The merge is one-to-one on ``key``.
    """
    pred = pd.read_csv(predictions_csv)
    dbn = pd.read_csv(dbnsfp_csv)
    keep = [
        "key", "dbnsfp_am", "dbnsfp_esm1b", "dbnsfp_eve", "dbnsfp_phylop",
        "dbnsfp_phastcons", "dbnsfp_gerp", "dbnsfp_cadd", "dbnsfp_mpc",
        "dbnsfp_revel", "dbnsfp_clinpred", "dbnsfp_varity_r", "dbnsfp_vest4",
        "dbnsfp_bayesdel", "dbnsfp_metasvm", "dbnsfp_metalr", "dbnsfp_primateai",
    ]
    data = pred.merge(dbn[[c for c in keep if c in dbn.columns]], on="key", how="left", validate="one_to_one")
    data["y"] = (data["label"] == "positive").astype(int)
    data["alpha"] = pd.to_numeric(data["score_AlphaMissense"], errors="coerce")
    data["esm1b"] = -pd.to_numeric(data["dbnsfp_esm1b"], errors="coerce")
    data["eve"] = pd.to_numeric(data["dbnsfp_eve"], errors="coerce")
    data["cadd"] = pd.to_numeric(data["dbnsfp_cadd"], errors="coerce")
    return prepare_features(data)[0]