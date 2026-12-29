"""Pangolin masked SNVs. Observations, coverage and evidence are separate concepts."""

from __future__ import annotations

import numpy as np
import pandas as pd

COMPONENTS = {
    "pangolin_gain_score": (0, 1, "float64"),
    "pangolin_gain_pos": (-50, 50, "Int16"),
    "pangolin_loss_score": (-1, 0, "float64"),
    "pangolin_loss_pos": (-50, 50, "Int16"),
}
COLUMNS = ("pangolin", *COMPONENTS)


def validate_components(frame: pd.DataFrame, *, allow_missing=False) -> None:
    """Validate signs and integer offsets before casting. Never turn a null into zero."""
    for name, (lower, upper, dtype) in COMPONENTS.items():
        value = (
            frame[name].astype("float64")
            if dtype == "float64"
            else pd.to_numeric(frame[name], errors="raise")
        )
        ok = value.between(lower, upper)
        if dtype == "Int16":
            ok &= value.mod(1).eq(0)
        if allow_missing:
            ok |= value.isna()
        if not ok.fillna(False).all():
            raise ValueError(f"Invalid matched Pangolin value for {name}")
        frame[name] = value.astype(dtype)


def maximum(frame: pd.DataFrame) -> pd.Series:
    """Return the largest absolute change for the selected gene only."""
    return np.maximum(frame.pangolin_gain_score, -frame.pangolin_loss_score).abs()


def validate_prepared(frame: pd.DataFrame) -> None:
    """Allow a scalar or all four components, checking consistency when both are supplied."""
    names = set(COMPONENTS).intersection(frame)
    if names:
        if names != COMPONENTS.keys():
            raise ValueError("Prepared Pangolin input needs all four gain/loss fields together")
        validate_components(frame, allow_missing=True)
        missing = frame[list(COMPONENTS)].isna()
        if (missing.any(axis=1) != missing.all(axis=1)).any():
            raise ValueError("Incomplete Pangolin gain/loss fields within a prepared row")
        derived = maximum(frame)
        if "pangolin" not in frame:
            frame["pangolin"] = derived
    if "pangolin" not in frame:
        raise ValueError("Prepared table is missing columns: pangolin. Regenerate with v2.")
    value = frame["pangolin"].astype("float64")
    if not (value.isna() | value.between(0, 1)).all():
        raise ValueError("Prepared pangolin must be between 0 and 1 or empty")
    # A tolerance could turn a tiny gain into a zero or cross the decision boundary.
    if names and not np.array_equal(value, derived, equal_nan=True):
        raise ValueError("Prepared pangolin disagrees with the gain/loss scores")
    ref = frame["REF"].astype(str).str.upper()
    alt = frame["ALT"].astype(str).str.upper()
    snv = ref.isin(list("ACGT")) & alt.isin(list("ACGT")) & ref.ne(alt)
    if (value.notna() & ~snv).any():
        raise ValueError("Prepared Pangolin scores require SNVs with distinct A/C/G/T alleles")
    frame["pangolin"] = value


# AAVC defaults for the masked GRCh38 SNV scores.
DEFAULT_MODE = "score"
MODES = (DEFAULT_MODE, "report-only")
BP4_MAX = 0.05
PP3_MIN = 0.15


def validate_thresholds(low: float, high: float) -> None:
    if not 0 <= low < high <= 1:
        raise ValueError("Require 0 <= --pangolin-bp4-max < --pangolin-pp3-min <= 1")


def scoring_enabled(config) -> bool:
    """Use Pangolin for evidence only when scoring is enabled."""
    mode = getattr(config, "pangolin_mode", "report-only")
    if mode not in MODES:
        raise ValueError(f"Unknown Pangolin mode: {mode!r}")
    return mode == "score"


def policy(config) -> dict:
    """Record the effective policy in cache and run metadata."""
    active = scoring_enabled(config)
    result = {
        "measure": "max(gain_score, -loss_score)",
        "missing": "unknown",
        "mode": "score" if active else "report_only",
    }
    if active:
        result.update(
            pp3_min_inclusive=config.pangolin_pp3_min,
            pp3="PP3_M",
            exclude_canonical_splice_pp3=True,
            bp4_max_inclusive=config.pangolin_bp4_max,
            bp4="BP4_M",
            bp7="BP7_P",
            mixed_missense="independent",
            mixed_pp3="strongest_once",
            mixed_bp4="both_benign_weaker_once",
            splice_ps1="local_comparators",
            research_only=True,
        )
    return result
