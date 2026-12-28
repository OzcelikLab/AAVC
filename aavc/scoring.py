"""The original AAVC point and odds model, independent of annotation sources."""

from __future__ import annotations

from collections.abc import Collection, Mapping
from math import inf
from typing import NamedTuple

# Dict insertion order is part of the public results and cache contract.
CRITERIA = (
    "PVS1",
    "PS1",
    "PS2",
    "PS3",
    "PS4",
    "PM1",
    "PM2",
    "PM3",
    "PM4",
    "PM5",
    "PM6",
    "PP1",
    "PP2",
    "PP3",
    "PP4",
    "PP5",
    "BA1",
    "BS1",
    "BS2",
    "BS3",
    "BS4",
    "BP1",
    "BP2",
    "BP3",
    "BP4",
    "BP5",
    "BP6",
    "BP7",
)

_STRENGTH = {
    "A": (inf, inf),
    "VS": (8, 350),
    "VS-": (6, 350**0.75),
    "S": (4, 350**0.5),
    "S-": (3, 350**0.375),
    "SM": (3, 350**0.375),
    "M": (2, 350**0.25),
    "P": (1, 350**0.125),
}


def evidence_weight(code: str | None) -> float:
    """Compare candidate strengths with the exact weights used by the scorer."""
    return _STRENGTH[code.split("_")[1]][0] if code else 0


class Score(NamedTuple):
    criteria: list[str]
    points: float
    probability: str
    classification: str


def _classification(points: float) -> str:
    # Explicit comparisons also preserve the legacy fall-through for NaN.
    if points <= -7:
        return "BENIGN"
    if points <= -1:
        return "LIKELY_BENIGN"
    if points <= 1:
        return "VUS-LOW"
    if points <= 3:
        return "VUS-MID"
    if points <= 5:
        return "VUS-HIGH"
    if points <= 9:
        return "LIKELY_PATHOGENIC"
    return "PATHOGENIC"


def score(criteria: Mapping[str, str | int | None], disabled: Collection[str] = ()) -> Score:
    """Apply switches at scoring time, retaining the evidence and flags."""
    selected = []
    points = 0
    odds = 1
    for name, code in criteria.items():
        if not code or name in disabled:
            continue
        selected.append(code)
        impact, strength = code.split("_")
        weight, factor = _STRENGTH[strength]
        if impact.startswith("B"):
            points -= weight
            # Multiplication by the reciprocal preserves the old rounding.
            odds *= factor**-1
        else:
            points += weight
            odds *= factor

    posterior = (odds * 0.1) / ((odds - 1) * 0.1 + 1)
    return Score(selected, points, f"{round(posterior * 100, 2)}%", _classification(points))
