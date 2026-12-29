"""Independent prediction candidates and a single mixed-mechanism decision.

Candidates carry evidence strengths only. They cannot mutate flags, PS1, loss
selection, or the criterion dictionary. None means that no points are justified.
"""

from __future__ import annotations

from .scoring import evidence_weight

_LEVELS = ("BP4_S", "BP4_SM", "BP4_M", "BP4_P", "PP3_P", "PP3_M", "PP3_SM", "PP3_S")
FUNCVEP_THRESHOLDS = {
    model: dict(zip(_LEVELS, cutoffs, strict=True))
    for model, cutoffs in {
        "funcvep_cte": (0.0106, 0.0171, 0.0278, 0.1407, 0.7976, 0.8803, 0.9370, 0.9758),
        "funcvep_cti": (0.0174, 0.0262, 0.0643, 0.1352, 0.6903, 0.8023, 0.8583, 0.9109),
        "funcvep_sp": (0.0159, 0.0276, 0.0803, 0.1654, 0.7646, 0.8933, 0.9351, 0.9943),
    }.items()
}
FUNCVEP_CTE_THRESHOLDS = FUNCVEP_THRESHOLDS["funcvep_cte"]


def funcvep(value: float | None, model: str) -> str | None:
    """Select protein evidence using the existing model-specific calibrations."""
    if value is None:
        return None
    thresholds = FUNCVEP_THRESHOLDS.get(model, FUNCVEP_CTE_THRESHOLDS)
    value = float(value)
    for level in ("PP3_S", "PP3_SM", "PP3_M", "PP3_P"):
        if value >= thresholds[level]:
            return level
    for level in ("BP4_S", "BP4_SM", "BP4_M", "BP4_P"):
        if value <= thresholds[level]:
            return level
    return None


def splice_band(value: float | None, low: float, high: float) -> str:
    """Keep unknown and measured intermediate values distinct, including in cache."""
    if value is None or not 0 <= value <= 1:
        return "missing"
    if value <= low:
        return "low"
    if value >= high:
        return "high"
    return "intermediate"


SPLICE_CODES = {
    "low": "BP4_M",
    "high": "PP3_M",
    "canonical_high": None,
    "intermediate": None,
    "missing": None,
}


def resolve_mixed(protein: str | None, splice: str | None) -> str | None:
    """Resolve two applicable mechanisms. A single applicable mechanism bypasses this."""
    damaging = [code for code in (protein, splice) if code and code.startswith("PP3_")]
    if damaging:
        return max(damaging, key=evidence_weight)
    if protein and splice and protein.startswith("BP4_") and splice.startswith("BP4_"):
        return min((protein, splice), key=evidence_weight)
    return None
