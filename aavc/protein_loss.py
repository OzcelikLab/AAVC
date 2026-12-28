"""Transcript-level reporting only. These values never enter evidence scoring.

Protein coordinates are one-based. A stop at k eliminates reference residue k
and its successors. For a frameshift, this measures the native sequence affected
from k onward, regardless of the length of the replacement tail. NMD is assigned
100 by reporting convention, not by measuring expression or decay efficiency.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .variant import SpliceEffect, Variant

Loss = tuple[float | None, str]
NOT_APPLICABLE: Loss = (None, "not_applicable")
UNKNOWN: Loss = (None, "unknown")
CONFLICT: Loss = (None, "conflict")
PREDICTED_NMD: Loss = (100.0, "predicted_nmd")


def _number(value) -> float | None:
    """Treat invalid reporting inputs as missing without failing the annotation."""
    if isinstance(value, bool):
        return None
    try:
        return float(value)
    except (TypeError, ValueError, OverflowError):
        return None


def truncation(v: Variant) -> Loss:
    if v.undergoes_NMD:
        return PREDICTED_NMD
    length = _number(v.prot_length)
    first = _number(v.aa_pos)
    if (
        length is None
        or first is None
        or not length.is_integer()
        or not first.is_integer()
        or not 1 <= first <= length
    ):
        return UNKNOWN
    basis = "truncation" if v.major_conseq == "stop_gained" else "truncation_estimate"
    return round(100 * ((length - first + 1) / length), 6), basis


def splice(effect: SpliceEffect, previous: Loss) -> Loss:
    """Use the selected splice effect, independent of flags from prior rules."""
    if previous == CONFLICT:
        return CONFLICT
    if effect.consequence == "UTR":
        # The UTR path leaves any previously selected coding effect in place.
        return NOT_APPLICABLE if previous == UNKNOWN else previous
    if effect.frameshift and effect.nmd:
        return PREDICTED_NMD
    fraction = _number(effect.lost)
    if fraction is None or not 0 <= fraction <= 1:
        return UNKNOWN
    return round(100 * fraction, 6), "vault"
