"""Resolve one annotation against the worker's prefetched reference data.

The repository owns the indexes. This module owns transcript selection,
interval semantics, and interpretation of the matching rows. The rules do
not construct SQL or modify reference rows.
"""

from __future__ import annotations

import math
import re
from functools import cached_property
from typing import TYPE_CHECKING, Any, NamedTuple

from . import pangolin, protein_loss
from .repository import like_contains
from .splice_ps1 import find_motif

if TYPE_CHECKING:
    from .repository import Repository

_INTEGER = re.compile(r"\d+")
_CODING_LOSS = frozenset({"stop_gained", "frameshift_variant", "stop_lost", "start_lost"})
_METRICS = (
    "pli",
    "loeuf",
    "mis_z",
    "hi_score",
    "mis_perc",
    "lof_perc",
    "freq_cutoff",
    "nhomalt",
)
# Keep the old per-annotation error for non-scalar matches.
_AMBIGUOUS = "The truth value of a Series is ambiguous. Use a.empty, a.bool(), a.item(), a.any() or a.all()."


class SpliceEffect(NamedTuple):
    consequence: str
    frameshift: bool | None = None
    nmd: bool | None = None
    lost: float | None = None
    start: float | None = None
    end: float | None = None
    skipped: list[int] | None = None


class Variant:
    """Evidence and scoring state for one transcript of one input allele."""

    def __init__(
        self,
        var_id: str,
        eff_data: dict[str, Any],
        freq_data: dict[str, Any],
        predictor: str,
        repository: Repository,
        *,
        pangolin_enabled: bool = True,
        pangolin_bp4_max: float = pangolin.BP4_MAX,
        pangolin_pp3_min: float = pangolin.PP3_MIN,
    ):
        self.repository = repository
        self.predictor = predictor
        self.var_id = var_id
        # Legacy splitting also determines how '-' alleles are interpreted.
        self.chr, pos, self.ref, self.alt = var_id.split("-")[:4]
        self.pos = int(pos)
        self.end_pos = self.pos + max(len(self.ref) - 1, 0)
        self._key = (self.chr, self.pos, self.ref, self.alt)
        self.gene = eff_data["gene"]
        self.gene_id = eff_data["gene_id"]
        self.tcpt_id = eff_data["tcpt_id"]
        self.strand = eff_data["strand"]
        self.nt_change = eff_data.get("nt_change")
        self.nt_pos = None
        if self.nt_change and "+" not in self.nt_change and "-" not in self.nt_change:
            self.nt_pos = int(_INTEGER.search(self.nt_change).group())

        self.aa_change = eff_data.get("aa_change")
        self.aa_pos = eff_data.get("aa_pos")
        self.FuncVEP = eff_data.get("funcvep")
        self.pangolin_enabled = pangolin_enabled
        self.pangolin = eff_data.get("pangolin") if pangolin_enabled else None
        self.pangolin_bp4_max = pangolin_bp4_max
        self.pangolin_pp3_min = pangolin_pp3_min
        self.phyloP100way = eff_data.get("phyloP100way")
        self.major_conseq = eff_data.get("major_conseq", "")
        self.all_conseqs = list(eff_data.get("all_conseqs", ()))
        # A leading splice label must not hide a single direct loss consequence.
        # Retain the supplied effect order for output and other interpretation.
        if self.major_conseq.startswith("splice_"):
            coding = [c for c in self.all_conseqs if not c.startswith("splice_")]
            if len(coding) == 1 and coding[0] in _CODING_LOSS:
                self.major_conseq = coding[0]
        self.perc_lost = None
        self.filt_af = freq_data.get("popmax", 0)
        self.hom_ac = freq_data.get("total_hom_ac", 0)

        self.domain = self.check_domains()
        self._load_gene()
        self._load_transcript()
        self.protein_loss = (
            protein_loss.UNKNOWN if self.is_splicing else protein_loss.NOT_APPLICABLE
        )
        self._load_clinvar()

        self.ACMG_criteria = self.ACMG_flags = self.ACMG_classification = None
        self.ACMG_score = None
        self.post_prob = 0.0

    def classify(self, PS4=None, deactivate_PM2=False, deactivate_PP5_BP6=False):
        from .rules import ACMG

        ACMG(self, self.predictor).classify(PS4, deactivate_PM2, deactivate_PP5_BP6)

    def _load_gene(self):
        row = self.repository.metrics(self.tcpt_id, self.gene_id) or {}
        (
            self.pLI,
            self.LOEUF,
            self.mis_z,
            self.HI_score,
            self.mis_perc,
            self.lof_perc,
            frequency,
            nhom,
        ) = (-1 if row.get(key) is None else row[key] for key in _METRICS)
        self.BS1_cutoff = self.BS2_cutoff = -1
        if frequency > 0:
            # Keep the exact iterative scaling used for near-boundary values.
            scaled, decimals = frequency, 0
            while scaled < 1:
                scaled *= 10
                decimals += 1
            factor = 10**decimals
            self.BS1_cutoff = math.ceil(frequency * factor) / factor
            self.BS2_cutoff = nhom + 2

        associations = self.repository.associations(self.gene_id)
        self.LOF_assoc = any(row["mop"] == "LOF" for row in associations)
        modes = {row["moi"] for row in associations if row["moi"]}
        if "BOTH" in modes or {"BIALLELIC", "MONOALLELIC"} <= modes:
            self.MOI = "BOTH"
        elif "X-LINKED" in modes:
            self.MOI = "X-LINKED"
        else:
            self.MOI = next(iter(modes)) if len(modes) == 1 else "UNKNOWN"
        self.is_in_LOF_gene = (
            3 <= self.HI_score <= 4
            or (self.HI_score != 40 and (-1 < self.LOEUF < 0.6 or self.pLI >= 0.9))
            or self.LOF_assoc
        )

    def _load_transcript(self):
        self._exons = self.repository.exons(self.tcpt_id, self.gene_id)
        if not self._exons:
            raise ValueError("Transcript/gene could not be matched")
        meta = self._exons[0]
        self.prot_length = meta["prot_length"] or None
        self.is_canonical = meta["is_canonical"]
        self.alt_start = meta["alt_start"]
        self.alt_stop = meta["alt_stop"]
        self.tln_start = meta["tss"]
        self.is_splicing = "splic" in self.major_conseq or any(
            "splic" in c for c in self.all_conseqs
        )
        self.splice_type = None
        self.exon = self.find_exon()
        self.tcpt_start = self.exon.get("tcpt_start")
        self.tcpt_end = self.exon.get("tcpt_end")
        self.exon_start = self.exon.get("exon_start")
        self.exon_end = self.exon.get("exon_end")
        self.coding_end = self.exon.get("coding_end")
        self.highest_freq = float(self.exon.get("highest_freq") or 0)
        # The old splice windows selected from a full transcript DataFrame.
        # In a column mixing numbers and NULLs, pandas supplied NaN. A
        # single-exon lookup instead supplied None, which can fail NMD.
        if self.splice_type:
            if self.coding_end is None and any(
                e["coding_end"] is not None for e in self._exons
            ):
                self.coding_end = math.nan
            if self.exon["highest_freq"] is None and any(
                e["highest_freq"] is not None for e in self._exons
            ):
                self.highest_freq = math.nan
        self.undergoes_NMD = False if self.is_at_canonical_splice_site() else self.check_NMD()

    def find_exon(self) -> dict:
        sign, pos = self.strand, self.pos
        if self.is_splicing:
            donor = [e for e in self._exons if -2 <= sign * (pos - e["exon_end"]) <= 8]
            acceptor = [e for e in self._exons if -20 <= sign * (pos - e["exon_start"]) <= 0]
            if bool(donor) != bool(acceptor):
                self.splice_type = "donor" if donor else "acceptor"
                matches = donor or acceptor
                if len(matches) > 1:
                    raise ValueError(_AMBIGUOUS)
                return matches[0]

        match = {}
        for exon in self._exons:
            if sign == 1:
                overlaps = exon["exon_start"] <= pos <= exon["exon_end"]
            else:
                overlaps = exon["exon_end"] <= pos <= exon["exon_start"]
            if overlaps:
                if match:
                    raise ValueError(_AMBIGUOUS)
                match = exon
        return match

    def is_at_canonical_splice_site(self) -> bool:
        if self.exon_start:
            if (self.pos - self.exon_start) * self.strand in (-1, -2):
                self.splice_type = "donor" if self.strand == -1 else "acceptor"
                return True
            if (self.pos - self.exon_end) * self.strand in (1, 2):
                self.splice_type = "acceptor" if self.strand == -1 else "donor"
                return True
        return False

    def check_NMD(self, splice_trunc_start=None) -> bool:
        # Use the same coding consequence that drives the truncation rule.
        if not self.all_conseqs or (
            splice_trunc_start is None
            and self.major_conseq not in ("stop_gained", "frameshift_variant")
        ):
            return False
        if splice_trunc_start:
            distance = abs(splice_trunc_start - self.tln_start)
        elif "_" in self.nt_change and "*" not in self.nt_change:
            distance = int(_INTEGER.search(self.nt_change).group())
        else:
            distance = abs(self.pos - self.tln_start)
        relative = abs(self.coding_end - distance)
        count = self.exon.get("exon_count")
        rank = self.exon.get("exon_rank")
        return not (
            distance <= 100
            or count == 1
            or rank == count
            or (count - rank == 1 and 0 <= relative <= 55)
        )

    def _load_clinvar(self):
        matches = self.repository.clinvar(*self._key, self.gene_id)
        if len(matches) > 1:
            # A singleton among duplicate rows raised len(numpy.int64) in
            # check_clinvar_status. Other duplicates failed in PP5/BP6.
            if any(
                sum(row[key] == 1 for row in matches) == 1
                for key in ("is_intrans", "is_denovo")
            ):
                raise TypeError("object of type 'numpy.int64' has no len()")
            raise ValueError(_AMBIGUOUS)
        self.clinvar = matches[0] if matches else {}
        self.is_intrans = self.clinvar.get("is_intrans", 0)
        self.is_denovo = self.clinvar.get("is_denovo", 0)

    def missense_stars(self) -> tuple[list[int], list[int]]:
        """Resolve PS1 and PM5 together using a single local neighborhood."""
        same, other = [], []
        if not self.repository.legacy_clinvar:
            if not self.aa_change or self.aa_pos is None:
                return same, other
            for row in self.repository.nearby(
                self.pos,
                chrom=self.chr,
                gene_id=self.gene_id,
                tcpt_id=self.tcpt_id,
                ref=self.ref,
                alt=self.alt,
            ):
                if not row["aa_change"] or str(row["aa_pos"]) != str(self.aa_pos):
                    continue
                if row["aa_change"] != self.aa_change:
                    other.append(row["star"])
                elif self.nt_change and row["nt_change"] and row["nt_change"] != self.nt_change:
                    same.append(row["star"])
            return same, other

        # Legacy rows can pack several annotations into one field.
        marker = f";{self.aa_pos if self.aa_pos is not None else ''};"
        for row in self.repository.nearby(self.pos):
            if row["enst_id"] is None or row["aa_change"] is None:
                continue
            if not like_contains(row["enst_id"], str(self.tcpt_id)):
                continue
            if like_contains(row["aa_change"], str(self.aa_change)):
                if row["nt_change"] is not None and not like_contains(
                    row["nt_change"], str(self.nt_change)
                ):
                    same.append(row["star"])
            elif marker in f";{row['aa_pos'] or ''};":
                other.append(row["star"])
        return same, other

    def clinvar_within(self, method="exon", query_start=None, query_end=None):
        if method == "gene":
            return self.repository.gene_counts(self.gene, self.chr, self.gene_id)
        if method == "splice_site":
            return self._splice_site_counts()
        if method == "alternative_start":
            query_start = self.tln_start
            query_end = self.tln_start + self.strand * (self.alt_start * 3 - 3)
        elif method == "domain":
            query_start, query_end = (
                self.domain["domain_start"],
                self.domain["domain_end"],
            )
        elif method != "range":
            query_start, query_end = self.exon_start, self.exon_end
        if query_start is None or query_end is None:
            return (0, 0)
        if self.repository.legacy_clinvar:
            return self.repository.clinvar_counts(self.chr, query_start, query_end)
        return self.repository.clinvar_counts(self.chr, query_start, query_end, self.gene_id)

    def _splice_site_counts(self):
        motif = find_motif(self._exons, self.strand, self.pos)
        if motif is None:
            return None
        if self.repository.legacy_clinvar:
            return self.repository.splice_counts(self.tcpt_id, self._key, motif)
        return self.repository.splice_counts(self.tcpt_id, self._key, motif, self.gene_id)

    def check_repeat(self) -> tuple[bool, bool]:
        repeats = self.repository.repeats(self.chr, self.strand, self.pos, self.end_pos)
        return bool(repeats), sum(row["pat_vars"] or 0 for row in repeats) > 0

    def check_homopolymer(self) -> bool:
        return self.repository.homopolymer(self.chr, self.strand, self.pos, self.end_pos)

    def check_regional_constraint(self, query_start=None, query_end=None) -> bool:
        return self.repository.regional_constraint(
            self.chr, self.strand, self.pos, query_start, query_end
        )

    def check_domains(self, extent="variant", query_start=None, query_end=None):
        if extent == "variant":
            if not isinstance(self.aa_pos, int):
                # This truthy placeholder suppresses the other PM1 branches.
                return {"domain": None, "domain_start": None, "domain_end": None}
            query_start = query_end = self.pos
        elif extent == "tcpt":
            query_start, query_end = self.tcpt_start, self.tcpt_end
            if query_start is None or query_end is None:
                return None
        rows = self.repository.domains(self.chr, self.strand, query_start, query_end, extent)
        if not rows:
            return None
        if extent == "variant":
            row = rows[0]
            return {
                "domain": row["domain_id"],
                "domain_start": row["start_pos"],
                "domain_end": row["end_pos"],
            }
        return {row["domain_id"]: (row["start_pos"], row["end_pos"]) for row in rows}

    def is_domain_lost(self) -> bool:
        """Apply the truncation endpoint test to every matching interval.

        A domain ID can have several intervals. Using check_domains("tcpt")
        here would collapse them to one interval per ID before testing.
        """
        if self.tcpt_start is None or self.tcpt_end is None:
            return False
        intervals = self.repository.domains(
            self.chr, self.strand, self.tcpt_start, self.tcpt_end, "tcpt"
        )
        low, high = (self.pos, self.tcpt_end) if self.strand == 1 else (self.tcpt_end, self.pos)
        return any(
            low <= row["start_pos"] <= high or low <= row["end_pos"] <= high
            for row in intervals
        )

    def get_func_class(self):
        rows = self.repository.functional(*self._key)
        if len(rows) > 1:
            raise ValueError(_AMBIGUOUS)
        return rows[0]["cls"] if rows else None

    @cached_property
    def vault_row(self) -> dict | None:
        """One canonical lookup per annotation, shared by loss scoring and BP7."""
        if not self.is_canonical:
            return None
        row = self.repository.vault(*self._key, self.strand)
        if row and getattr(self.repository, "last_vault_conflict", False) is True:
            self.protein_loss = protein_loss.CONFLICT
        return row

    def get_missplicing(self) -> SpliceEffect | None:
        row = self.vault_row
        if not row:
            return None
        frame = row["frame"]
        if frame in ("Start_Lost", "Stop_Lost", "UTR"):
            return SpliceEffect(frame.replace("_", "").upper())
        if frame not in ("I", "F", "Inframe_w_stop_codon"):
            raise ValueError(f"Unknown vault frame {frame!r}")
        consequence = "STOPGAINED" if frame == "Inframe_w_stop_codon" else row["csq_imp"]
        if consequence is None:
            return None
        skipped = [int(x) for x in row["csq_pos"].split("-")] if consequence == "ES" else None
        nmd = False if row["escapes_nmd"] == 1 else self.check_NMD(row["trunc_start"])
        return SpliceEffect(
            consequence,
            frame != "I",
            nmd,
            row["perc_lost"],
            row["trunc_start"],
            row["trunc_end"],
            skipped,
        )

    def get_lowest_freq(self, exons) -> float:
        selected = set(exons)
        values = [e["highest_freq"] for e in self._exons if e["exon_rank"] in selected]
        if not values:
            raise ValueError(_AMBIGUOUS)
        # The SQL sort put NULLs after every actual frequency.
        return min((v for v in values if v is not None), default=0) or 0
