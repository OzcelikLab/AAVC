"""Truncation, translation start and splice branches of the AAVC rule set.

Coding and splice loss are separate hypotheses. Only one contributes PVS1
and its matching protein-loss estimate. Splice PS1 is scored independently.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from . import protein_loss
from .scoring import evidence_weight
from .splice_ps1 import apply_splice_ps1

if TYPE_CHECKING:
    from .rules import ACMG
    from .variant import SpliceEffect, Variant

_NEAREST = re.compile(r"(\d+)(?=[+-_])")


class _MissingSpliceFraction(ValueError):
    """The selected vault rule needs a fraction that is absent from its row."""


@dataclass(slots=True)
class _Loss:
    report: protein_loss.Loss
    pvs1: str | None = None
    pm4: bool = False
    fraction: float | None = None
    flags: list[str] = field(default_factory=list)


def assess_loss(a: ACMG) -> _Loss | None:
    """Keep the strongest PVS1 once, preferring direct coding evidence on ties."""
    v = a.variant
    coding = _coding_loss(v)
    try:
        splice = assess_splicing(a)
    except _MissingSpliceFraction:
        if not coding or not coding.pvs1:
            raise
        a.flags.append("SPLICE_LOSS_FRACTION_UNKNOWN")
        splice = None
    selected = coding
    if splice is not None and (
        coding is None
        or evidence_weight(splice.pvs1) > evidence_weight(coding.pvs1)
        or (splice.pm4 and not coding.pvs1)
    ):
        selected = splice

    a.criteria["PVS1"] = 0
    if selected is None:
        return None
    a.criteria["PVS1"] = selected.pvs1 or 0
    if selected.pvs1:
        # A length change cannot contribute PM4 again for the same allele.
        a.criteria["PM4"] = 0
    elif selected.pm4:
        a.criteria["PM4"] = "PM4_M"
    a.flags.extend(selected.flags)
    v.protein_loss = selected.report
    v.perc_lost = selected.fraction
    return selected


def _coding_loss(v: Variant) -> _Loss | None:
    if v.major_conseq not in ("stop_gained", "frameshift_variant", "start_lost", "stop_lost"):
        return None
    result = _Loss(report=v.protein_loss)
    if v.major_conseq in ("stop_gained", "frameshift_variant"):
        if "stop_retained_variant" in v.all_conseqs:
            return None
        _truncation(v, result)
    elif v.major_conseq == "stop_lost":
        if v.alt_stop == -1:
            result.pvs1 = "PVS1_VS"
            result.flags.append("NO_ALTERNATIVE_STOP")
        elif v.alt_stop == -2:
            result.flags.append("UNDEFINED_TCPT_SEQ")
    elif v.major_conseq == "start_lost":
        _translation_start(v, result)
    return result


def _translation_start(v: Variant, result: _Loss) -> None:
    result.pvs1 = "PVS1_M"
    if v.alt_start <= 0:
        result.flags.append("NO_RESCUE_START_CODON_IN_TRANSCRIPT")
        return
    result.flags.append("RESCUE_START_CODON")
    if v.alt_start / v.prot_length > 0.25:
        result.flags.append("MORE_THAN_25%_OF_PROTEIN_LOST")
        return

    result.flags.append("LESS_THAN_25%_OF_PROTEIN_LOST")
    alt_pos = v.tln_start + v.strand * (v.alt_start * 3 - 2)
    pathogenic, _ = v.clinvar_within("alternative_start")
    domains = v.check_domains("tcpt") or {}
    low, high = (v.tln_start, alt_pos) if v.strand == 1 else (alt_pos, v.tln_start)
    domain_lost = any(low <= pos <= high for interval in domains.values() for pos in interval)
    if pathogenic >= 1:
        result.flags.append("AT_LEAST_ONE_P/LP_REPORTED_IN_LOST_REGION")
    elif not domain_lost:
        result.pvs1 = "PVS1_P"


def _truncation(v: Variant, result: _Loss) -> None:
    result.report = protein_loss.truncation(v)
    if v.major_conseq == "frameshift_variant":
        if v.check_homopolymer():
            result.flags.append("FRAMESHIFT_IN_HOMOPOLYMER")
        if v.check_repeat()[0]:
            result.flags.append("FRAMESHIFT_IN_REPEAT")
    if v.undergoes_NMD:
        result.flags.append("UNDERGOES_NMD")
        result.pvs1 = "PVS1_VS"
        return

    result.flags.append("ESCAPES_NMD")
    pathogenic, benign = v.clinvar_within()
    if pathogenic / (pathogenic + benign + 0.5) > 0.5:
        result.pvs1 = "PVS1_S"
        result.flags.append("REMOVES_EXON_ENRICHED_FOR_P/LP_VARIANTS")
    elif v.check_regional_constraint():
        result.pvs1 = "PVS1_S"
        result.flags.append("CONSTRAINED_REGION")
    elif v.is_domain_lost():
        result.pvs1 = "PVS1_S"
        result.flags.append("ALTERS_FUNCTIONAL_DOMAIN")
    elif v.exon_start and v.highest_freq >= 0.01:
        result.flags.append("EXON_HARBORS_COMMON_LOF")
    else:
        if v.aa_pos:
            closest = v.aa_pos
        elif "stop_lost" in v.all_conseqs:
            closest = v.prot_length
        else:
            closest = math.ceil(int(_NEAREST.findall(v.nt_change)[0]) / 3)
        result.fraction = float(1 - closest / v.prot_length)
        _protein_loss(result, result.fraction, "PVS1_S")


def _protein_loss(result: _Loss, fraction: float, strong: str) -> None:
    if fraction >= 0.1:
        result.pvs1 = strong
        result.flags.append("AT_LEAST_10%_OF_PROTEIN_LOST")
    else:
        result.pvs1 = "PVS1_M"
        result.flags.append("LESS_THAN_10%_OF_PROTEIN_LOST")


def assess_splicing(a: ACMG) -> _Loss | None:
    """Return a splice loss candidate without modifying the coding result."""
    v = a.variant
    if not v.is_splicing:
        return None

    effect = v.get_missplicing()
    if effect:
        _splice_ps1(a)
        return _annotated_splice(v, effect)
    if v.is_at_canonical_splice_site():
        _splice_ps1(a)
    elif v.pangolin is not None and v.pangolin_pp3_min <= v.pangolin <= 1:
        # PS1 discovery uses the raw splice score even when protein PP3 wins.
        # The loss pass never writes PP3, BP4 or prediction flags.
        _splice_ps1(a)
    return None


def _splice_ps1(a: ACMG) -> None:
    counts = a.variant.clinvar_within("splice_site")
    apply_splice_ps1(a, counts)


def _annotated_splice(v: Variant, effect: SpliceEffect) -> _Loss:
    result = _Loss(
        report=protein_loss.splice(effect, v.protein_loss),
        fraction=None if effect.lost is None else float(effect.lost),
    )
    if effect.frameshift:
        if effect.consequence == "STOPGAINED":
            result.flags.extend(("RETAINED_INTRON_W_STOP_CODON", "INFRAME"))
        else:
            result.flags.append("FRAMESHIFT")
        if effect.nmd:
            result.flags.append("UNDERGOES_NMD")
            result.pvs1 = "PVS1_VS-"
        else:
            result.flags.append("ESCAPES_NMD")
            _splice_loss(v, effect, result)
    elif effect.consequence == "STARTLOST":
        result.flags.append("MIS-SPLICING_ABOLISHING_START_CODON")
        result.pvs1 = "PVS1_P"
    elif effect.consequence == "STOPLOST":
        result.flags.append("MIS-SPLICING_ABOLISHING_STOP_CODON")
        result.pm4 = True
    elif effect.consequence == "UTR":
        result.flags.append("SPLICE_AFFECTING_UTR")
    elif effect.frameshift is False:
        result.flags.append("INFRAME")
        _splice_loss(v, effect, result)

    return result


def _splice_loss(v: Variant, effect: SpliceEffect, result: _Loss) -> None:
    """Domain, enrichment and constraint have different precedence by frame."""
    start, end = effect.start, effect.end
    pathogenic, benign = v.clinvar_within("range", start, end)
    if not effect.frameshift and v.check_domains("range", start, end):
        flag = "ALTERS_FUNCTIONAL_DOMAIN"
    elif pathogenic / (pathogenic + benign + 0.5) > 0.5:
        flag = "EXON_ENRICHED_FOR_P/LP_VARIANTS"
    elif v.check_regional_constraint(start, end):
        flag = "CONSTRAINED_REGION"
    elif effect.frameshift and v.check_domains("range", start, end):
        flag = "ALTERS_FUNCTIONAL_DOMAIN"
    else:
        if effect.frameshift:
            frequency = v.highest_freq if v.exon_start else 0
        elif effect.consequence == "ES":
            frequency = v.get_lowest_freq(effect.skipped)
        else:
            frequency = v.highest_freq
        if frequency >= 0.01:
            result.flags.append(
                "EXON_HARBORS_COMMON_LOF"
                if effect.frameshift
                else "LOF_VARIANTS_COMMON_IN_EXON"
            )
        elif effect.lost is None or not 0 <= effect.lost <= 1:
            raise _MissingSpliceFraction(
                "Missing or invalid vault protein-loss fraction (perc_lost)"
            )
        else:
            _protein_loss(result, effect.lost, "PVS1_S-")
        return
    result.pvs1 = "PVS1_S-"
    result.flags.append(flag)
