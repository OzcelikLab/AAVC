"""Conservative positional eligibility for computational BP7 (Walker et al., 2023)."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .variant import Variant

_SYNONYMOUS = "synonymous_variant"
_INTRON = "intron_variant"
# VEP can also label the outer donor region at +7/+8.
_REGION = frozenset({"splice_region_variant", "splice_donor_region_variant"})
_BASES = frozenset("ACGT")


def eligible(v: Variant) -> bool:
    """Require a measured low Pangolin score before checking exon boundaries."""
    if v.pangolin is None or not 0 <= v.pangolin <= v.pangolin_bp4_max:
        return False
    if v.ref not in _BASES or v.alt not in _BASES or v.ref == v.alt:
        return False
    effects = set(v.all_conseqs).difference(_REGION)
    if effects == {_SYNONYMOUS}:
        # Require actual exonic overlap even if a splice window selected the exon.
        if v.exon_start is None or v.exon_end is None:
            return False
        return v.strand * (v.pos - v.exon_start) >= 1 and v.strand * (v.exon_end - v.pos) >= 3
    if effects != {_INTRON} or v.strand not in (-1, 1):
        return False
    return _outside_splice_regions(v)


def _outside_splice_regions(v: Variant) -> bool:
    """Identify both flanking exons in transcript order, even on the minus strand."""
    donor = acceptor = None
    left_rank = right_rank = None
    for exon in v._exons:
        start, end = exon["exon_start"], exon["exon_end"]
        rank = exon["exon_rank"]
        if start is None or end is None or rank is None:
            return False
        after = v.strand * (v.pos - end)
        before = v.strand * (start - v.pos)
        if after > 0:
            if donor is None or after < donor:
                donor, left_rank = after, rank
            elif after == donor:
                return False
        elif before > 0:
            if acceptor is None or before < acceptor:
                acceptor, right_rank = before, rank
            elif before == acceptor:
                return False
        else:
            return False  # Contradictory intron label inside an exon.
    return (
        donor is not None
        and donor >= 7
        and acceptor is not None
        and acceptor >= 21
        and right_rank == left_rank + 1
    )
