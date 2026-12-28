"""AAVC's local PS1 discovery heuristic. Proximity cannot verify an RNA event."""

from __future__ import annotations

import re
from bisect import bisect_left
from typing import NamedTuple


class SpliceMotif(NamedTuple):
    """Inclusive genomic coordinates, irrespective of transcript direction."""

    start: int
    end: int
    pair_start: int
    pair_end: int


def find_motif(exons, strand: int, pos: int) -> SpliceMotif | None:
    """Return one donor or acceptor motif, avoiding ambiguous nearby junctions."""
    if strand not in (-1, 1):
        return None
    found = None
    for exon in exons:
        rank, count = exon.get("exon_rank"), exon.get("exon_count")
        if count == 1:
            continue
        start, end = exon["exon_start"], exon["exon_end"]
        # Donor: three exonic bases and the next six intronic bases.
        if (
            end is not None
            and not (count and rank == count)
            and -2 <= strand * (pos - end) <= 6
        ):
            if found is not None:
                return None
            found = SpliceMotif(
                *sorted((end - 2 * strand, end + 6 * strand)),
                *sorted((end + strand, end + 2 * strand)),
            )
        # Acceptor: twenty intronic bases and the first exonic base.
        if start is not None and rank != 1 and -20 <= strand * (pos - start) <= 0:
            if found is not None:
                return None
            found = SpliceMotif(
                *sorted((start - 20 * strand, start)),
                *sorted((start - 2 * strand, start - strand)),
            )
    return found


_DNA = re.compile("[ACGT]+")


def literal_allele(pos: int, ref: str, alt: str) -> tuple[int, str, str] | None:
    """Require one unambiguous REF/ALT. Trim redundant padding for identity only."""
    if not ref or not alt:
        return None
    ref, alt = ref.upper(), alt.upper()
    if ref == alt or not _DNA.fullmatch(ref) or not _DNA.fullmatch(alt):
        return None
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos += 1
        ref, alt = ref[1:], alt[1:]
    return pos, ref, alt


def local_counts(rows, query, version, motif: SpliceMotif):
    """Count distinct other alleles. Rows are already scoped by chromosome and ENST."""
    pos, ref, _ = query
    left = bisect_left(rows, (motif.start,))
    right = bisect_left(rows, (motif.end + 1,), left)
    labels = {}
    for i in range(left, right):
        point, other_ref, other_alt, tx_version, cls = rows[i]
        if version and version != tx_version:
            continue
        key = (point, other_ref, other_alt)
        if key == query:
            continue
        if point == pos and not (ref.startswith(other_ref) or other_ref.startswith(ref)):
            continue
        # A repeated P and LP allele counts once as P. Do not borrow support from
        # an allele with a conflicting non-pathogenic label on this transcript.
        prior = labels.get(key, "LP")
        if cls not in ("P", "LP") or prior is None:
            labels[key] = None
        elif cls == "P" or prior == "P":
            labels[key] = "P"
        else:
            labels[key] = "LP"

    p_nt = lp_nt = p_region = lp_region = p_pair = 0
    in_pair = motif.pair_start <= pos <= motif.pair_end
    for (point, _, _), cls in labels.items():
        if cls == "P":
            p_region += 1
            p_nt += point == pos
            p_pair += in_pair and motif.pair_start <= point <= motif.pair_end
        elif cls == "LP":
            lp_region += 1
            lp_nt += point == pos
    return p_nt, lp_nt, p_region, lp_region, p_pair


_RANK = {"PS1_P": 1, "PS1_M": 2, "PS1_S": 3, "PS1_VS": 4}


def apply_splice_ps1(assessment, counts):
    """Retain the strongest eligible PS1 exactly once, recording both sources."""
    if not counts:
        return
    p_nt, _, p_region, lp_region, p_pair = counts
    if p_nt or p_pair:
        candidate = "PS1_S"
    elif p_region > 3:
        candidate = "PS1_M"
    elif lp_region:
        candidate = "PS1_P"
    else:
        return

    previous = assessment.criteria["PS1"]
    assessment.flags.append("PS1_SPLICE_LOCAL_" + candidate[4:])
    if previous:
        assessment.flags.append("PS1_MISSENSE_" + previous[4:])
    if not previous or _RANK[candidate] > _RANK[previous]:
        assessment.criteria["PS1"] = candidate
