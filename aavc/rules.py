"""AAVC evidence rules in their original evaluation order.

An assessment can defer predictor-dependent evidence to the final scoring
pass. This lets the same cached evidence serve multiple FuncVEP models.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import bp7, loss, prediction
from .prediction import FUNCVEP_CTE_THRESHOLDS as FUNCVEP_CTE_THRESHOLDS
from .prediction import FUNCVEP_THRESHOLDS as FUNCVEP_THRESHOLDS
from .scoring import CRITERIA, score

if TYPE_CHECKING:
    from .variant import Variant


# Strengths for a damaging (PS3) or neutral (BS3) functional assay.
_DEFAULT_ASSAY = ("S", "M")
_ASSAY = {
    "ENSG00000177000": ("S", "P"),  # MTHFR
    "ENSG00000157978": ("S", "S"),  # LDLRAP1
    "ENSG00000012048": ("S", "S"),  # BRCA1
    "ENSG00000160200": ("M", "M"),  # CBS
    "ENSG00000171862": ("M", "M"),  # PTEN
    "ENSG00000256269": ("M", "S"),  # HMBS
    "ENSG00000141510": ("M", "M"),  # TP53
    "ENSG00000106633": ("M", "P"),  # GCK
    "ENSG00000203879": ("S", "S"),  # GDI1
    "ENSG00000163930": ("S", "S"),  # BAP1
    "ENSG00000036473": ("S", "P"),  # OTC
}

_BA1_EXCEPTIONS = {"ENSG00000244734": 0.05479, "ENSG00000010704": 0.14959}
_STAR_STRENGTH = {4: "A", 3: "VS", 2: "S", 1: "M"}


class ACMG:
    """State of an individual assessment, isolated from the worker's indexes."""

    known_risk_variants = frozenset(
        {
            "3-165830741-T-C",
            "7-117509089-C-T",
            "1-169549811-C-T",
            "X-154536002-C-T",
            "9-36217448-C-T",
            "6-26090951-C-G",
            "6-26092913-G-A",
        }
    )

    def __init__(self, variant: Variant, predictor: str):
        self.variant = variant
        self.predictor = predictor
        self.criteria: dict[str, str | int | None] = dict.fromkeys(CRITERIA)
        self.flags: list[str] = []
        self.classification = None
        self.funcvep_deferred = self._defer_funcvep = False
        # None means splice prediction does not participate in FuncVEP resolution.
        # "missing" means it does participate, but its measurement is unknown.
        self.mixed_splice_band: str | None = None

    def calc_ACMG_class(self, deactivated_criteria=None):
        result = score(self.criteria, deactivated_criteria or ())
        self.classification = result.classification
        self.variant.ACMG_classification = result.classification
        self.variant.ACMG_criteria = result.criteria
        self.variant.ACMG_flags = sorted(set(self.flags))
        self.variant.ACMG_score = result.points
        self.variant.post_prob = result.probability

    def classify(
        self,
        PS4=None,
        deactivate_PM2=False,
        deactivate_PP5_BP6=False,
        *,
        defer_funcvep=False,
    ):
        self._defer_funcvep = defer_funcvep
        self.funcvep_deferred = False
        missense = "missense" in self.variant.major_conseq
        if missense:
            same, other = self.variant.missense_stars()
            self.PS1(same)
        self.PS2()
        self.PS3_BS3()
        self.PM1()
        self.PM2()
        self.PM3()
        pm4_flag = self.PM4_BP3()
        if missense:
            self.PM5(other)
        self.PP2()
        silent = bp7.eligible(self.variant) and self.variant.vault_row is None
        self.PP3_BP4(benign_splice=silent)
        self.PP5_BP6()
        if self.variant.var_id in self.known_risk_variants:
            self.flags.append("COMMON_KNOWN_RISK_VARIANT")
        else:
            self.BA1()
            self.BS1()
            self.BS2()
        self.BP1()
        loss_evidence = loss.assess_loss(self)
        if pm4_flag and self.criteria["PM4"]:
            self.flags.append(pm4_flag)
        if (
            silent
            and self.criteria["BP4"]
            and not self.criteria["PP3"]
            and not self.criteria["PS1"]
            and loss_evidence is None
        ):
            self.criteria["BP7"] = "BP7_P"
        self.criteria["PS4"] = PS4 if PS4 in ("PS4_S", "PS4_M") else None
        if not defer_funcvep:
            disabled = []
            if deactivate_PM2:
                disabled.append("PM2")
            if deactivate_PP5_BP6:
                disabled.extend(("PP5", "BP6"))
            self.calc_ACMG_class(disabled)

    def PM2(self):
        v = self.variant
        rare = v.filt_af == 0
        if v.BS1_cutoff != -1:
            rare = rare or v.filt_af <= v.BS1_cutoff / 10
        elif v.MOI in ("BOTH", "BIALLELIC", "AR"):
            rare = rare or v.filt_af <= 0.01
        elif not v.MOI or v.MOI in ("MONOALLELIC", "AD", "X-LINKED", "XL"):
            rare = rare or v.filt_af <= 0.005
        self.criteria["PM2"] = "PM2_P" if rare else 0
        if rare:
            self.flags.append("RARE_VARIANT")

    def BA1(self):
        v = self.variant
        cutoff = _BA1_EXCEPTIONS.get(v.gene_id, 0.05)
        self.criteria["BA1"] = 0
        if v.filt_af > cutoff:
            self.criteria["BA1"] = "BA1_A"
            self.flags.append("POLYMORPHISM")
        elif v.gene_id in _BA1_EXCEPTIONS:
            self.flags.append("BA1_EXCEPTION")

    def BS1(self):
        cutoff = self.variant.BS1_cutoff
        exceeds = self.variant.filt_af > (0.015 if cutoff == -1 else cutoff)
        self.criteria["BS1"] = "BS1_S" if exceeds else 0
        if exceeds:
            self.flags.append("TOO_COMMON_FOR_DISEASE")

    def BS2(self):
        cutoff = self.variant.BS2_cutoff
        exceeds = self.variant.hom_ac > (2 if cutoff == -1 else cutoff)
        self.criteria["BS2"] = "BS2_P" if exceeds else 0
        if exceeds:
            self.flags.append("OBSERVED_HOMOZYGOUS")

    def PS1(self, stars: list[int]):
        if len(stars) > 1:
            self.criteria["PS1"] = "PS1_S"
            self.flags.append("SAME_AA_CHANGE_REPORTED_P/LP")
        elif stars:
            star = stars[0]
            if star == 0:
                self.criteria["PS1"] = "PS1_P"
            elif star >= 1:
                self.criteria["PS1"] = (
                    "PS1_M" if star == 1 else "PS1_S" if star == 2 else "PS1_VS"
                )
                self.flags.append("SAME_AA_CHANGE_REPORTED_P/LP")
        else:
            self.criteria["PS1"] = 0

    def PS2(self):
        self.criteria["PS2"] = 0
        if self.variant.is_denovo == 1:
            self.criteria["PS2"] = "PS2_S"
            self.flags.append("DE_NOVO")

    def PS3_BS3(self):
        assay = self.variant.get_func_class()
        if assay in (None, 0, 2):
            self.criteria["BS3"] = self.criteria["PS3"] = 0
        if assay == 0:
            self.flags.append("IN_VITRO_NEUTRAL_IMPACT")
            self.criteria["BS3"] = "BS3_" + _ASSAY.get(self.variant.gene_id, _DEFAULT_ASSAY)[1]
        elif assay == 2:
            self.flags.append("IN_VITRO_DAMAGING_IMPACT")
            self.criteria["PS3"] = "PS3_" + _ASSAY.get(self.variant.gene_id, _DEFAULT_ASSAY)[0]

    def PM3(self):
        self.criteria["PM3"] = 0
        if self.variant.is_intrans == 1:
            self.criteria["PM3"] = "PM3_M"
            self.flags.append("IN_TRANS")

    def PM5(self, stars: list[int]):
        if len(stars) > 1:
            self.criteria["PM5"] = "PM5_S"
            self.flags.append("DIFFERENT_CHANGES_IN_SAME_CODON_REPORTED_P/LP")
        elif not stars or stars[0] == 0:
            self.criteria["PM5"] = 0
        elif stars[0] >= 1:
            self.criteria["PM5"] = "PM5_P" if stars[0] == 1 else "PM5_M"
            self.flags.append("DIFFERENT_CHANGE_IN_SAME_CODON_REPORTED_P/LP")

    def PP5_BP6(self):
        row = self.variant.clinvar
        if not row:
            self.criteria["PP5"] = self.criteria["BP6"] = 0
            return
        star = row["star"]
        strength = _STAR_STRENGTH.get(star, "P")
        if row["cls"] in ("P", "LP"):
            self.criteria["PP5"] = f"PP5_{strength}"
            self.flags.append(f"REPORTED_P/LP_{star}_STAR(S)")
        elif row["cls"] in ("B", "LB"):
            self.criteria["BP6"] = f"BP6_{strength}"
            self.flags.append(f"REPORTED_B/LB_{star}_STAR(S)")

    def PM4_BP3(self) -> str | None:
        """Return the PM4 flag for use only if PM4 survives PVS1 selection."""
        v = self.variant
        if v.major_conseq in ("inframe_insertion", "inframe_deletion"):
            within, pathogenic = v.check_repeat()
            if within and not pathogenic:
                self.criteria["BP3"] = "BP3_P"
                self.flags.append("IN_REDUNDANT_REPEAT")
            else:
                self.criteria["PM4"] = "PM4_M"
                return (
                    "CRITICAL_REPEAT"
                    if within
                    else "PROTEIN_LENGTH_CHANGES_IN_NON-REPEAT_REGION"
                )
        elif v.major_conseq == "stop_lost" and v.alt_stop != -1:
            self.criteria["PM4"] = "PM4_M"
            return "PROTEIN_LENGTH_CHANGED"
        else:
            self.criteria["PM4"] = 0
        return None

    def _record_prediction(self, code: str | None):
        """Write the final result only. Suppressed candidates never emit flags."""
        self.criteria["PP3"] = self.criteria["BP4"] = 0
        if code:
            key = code.partition("_")[0]
            self.criteria[key] = code
            self.flags.append(
                "PATHOGENIC_IN_SILICO_PREDICTION" if key == "PP3"
                else "BENIGN_IN_SILICO_PREDICTION"
            )

    def _apply_funcvep_cte_prediction(self):
        """Apply the active protein model, including on deferred cache replay."""
        if self._defer_funcvep:
            self.funcvep_deferred = True
            self._record_prediction(None)
            return
        code = prediction.funcvep(self.variant.FuncVEP, self.predictor)
        if self.mixed_splice_band is not None:
            splice = prediction.SPLICE_CODES[self.mixed_splice_band]
            code = prediction.resolve_mixed(code, splice)
        self._record_prediction(code)

    def _splice_prediction_band(self) -> str:
        """Exclude splice PP3 at donor +1/+2 and acceptor -1/-2 (Walker et al., Table 3)."""
        v = self.variant
        band = prediction.splice_band(v.pangolin, v.pangolin_bp4_max, v.pangolin_pp3_min)
        if band != "high":
            return band
        if "splice_donor_variant" in v.all_conseqs or "splice_acceptor_variant" in v.all_conseqs:
            return "canonical_high"
        # Check broader splice labels against this transcript's intron boundaries.
        for exon in v._exons:
            start, end = exon["exon_start"], exon["exon_end"]
            rank, count = exon["exon_rank"], exon["exon_count"]
            if count == 1:
                continue
            if start is not None and rank != 1 and (start - v.pos) * v.strand in (1, 2):
                return "canonical_high"
            if end is not None and rank != count and (v.pos - end) * v.strand in (1, 2):
                return "canonical_high"
        return band

    def PP3_BP4(self, *, benign_splice=False):
        """Resolve predictions once before the independent PS1 and loss lookups."""
        v = self.variant
        self.mixed_splice_band = None
        mixed = v.is_splicing and any("missense" in term for term in v.all_conseqs)
        if mixed and v.pangolin_enabled:
            self.mixed_splice_band = self._splice_prediction_band()
            self._apply_funcvep_cte_prediction()
        elif (v.is_splicing or benign_splice) and v.pangolin is not None:
            band = self._splice_prediction_band()
            self._record_prediction(prediction.SPLICE_CODES[band])
        else:
            self._apply_funcvep_cte_prediction()

    def PM1(self):
        self.criteria["PM1"] = 0
        v = self.variant
        if "missense" not in v.major_conseq:
            return
        if v.domain:
            pathogenic, benign = v.clinvar_within("domain")
            flag = "CRITICAL_DOMAIN"
        elif v.check_regional_constraint():
            self.criteria["PM1"] = "PM1_M"
            self.flags.append("CONSTRAINED_REGION")
            return
        else:
            pathogenic, benign = v.clinvar_within("exon")
            flag = "EXONIC_HOTSPOT"
        if pathogenic / (pathogenic + benign + 0.5) > 0.5:
            self.criteria["PM1"] = "PM1_M"
            self.flags.append(flag)

    def PP2(self):
        self.criteria["PP2"] = 0
        v = self.variant
        if "missense" not in v.major_conseq:
            return
        if v.mis_z > 3.09:
            self.criteria["PP2"] = "PP2_P"
            self.flags.append("MISSENSE_INTOLERANT_GENE")
        else:
            pathogenic, benign = v.clinvar_within("gene")
            if pathogenic / (benign + pathogenic + 0.5) > 0.5:
                self.criteria["PP2"] = "PP2_P"
                self.flags.append("ENRICHED_FOR_P/LP_MISSENSE")

    def BP1(self):
        self.criteria["BP1"] = 0
        if "missense" in self.variant.major_conseq and self.variant.lof_perc > 0.85:
            self.criteria["BP1"] = "BP1_P"
            self.flags.append("MISSENSE_IN_LOF_GENE")
