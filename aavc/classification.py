"""Adapt one prepared row to the original evidence and scoring contracts."""

from __future__ import annotations

import re
import time
import traceback
from collections.abc import Mapping
from typing import Any

from . import pangolin
from .cache import CacheContractError, collect_evidence, finish_assessment
from .config import RunConfig
from .notation import Query
from .repository import Repository
from .variant import Variant
from .variants import is_missing, normalize_bool, optional_float, optional_int


def build_effect_data(row: Mapping[str, Any], repository: Repository):
    """Use the exon strand and canonical status recorded for this transcript."""
    chromosome = str(row["__chromosome"])
    position = str(row["__position"])
    ref = str(row["__ref"])
    alt = str(row["__alt"])
    genomic_id = f"{chromosome}-{position}-{ref}-{alt}"

    tcpt_id = None if is_missing(row.get("enst_id")) else str(row["enst_id"]).strip()
    if tcpt_id is None:
        raise ValueError(f"No ENST transcript for annotation {row['annotation_id']}")

    gene_id = None if is_missing(row.get("ensg_id")) else str(row["ensg_id"])
    exons = repository.exons(tcpt_id, gene_id)
    if not exons:
        if not repository.legacy_clinvar:
            raise LookupError(f"Transcript/gene could not be matched: {tcpt_id}, {gene_id}")
        raise LookupError(f"Transcript could not be matched: {tcpt_id}")
    strand = int(exons[0]["strand"])
    is_canonical = normalize_bool(exons[0].get("is_canonical"))
    effect_text = "" if is_missing(row.get("effect")) else str(row["effect"])
    consequences = [item for item in effect_text.split("&") if item]
    major_consequence = consequences[0] if consequences else ""

    raw_nt_change = row.get("nt_change")
    if is_missing(raw_nt_change):
        nt_change = None
    else:
        nt_notation = str(raw_nt_change).strip()
        if nt_notation.startswith("c."):
            nt_notation = nt_notation[2:]
        nt_change = f"c.{Query.convert_nt_notation(nt_notation)}"

    raw_aa_change = row.get("aa_change")
    if is_missing(raw_aa_change):
        aa_change = None
        aa_pos = None
    else:
        aa_notation = str(raw_aa_change).strip()
        if aa_notation.startswith("p."):
            aa_notation = aa_notation[2:]
        aa_change = f"p.{Query.convert_aa_notation(aa_notation)}"
        match = re.match(r"p\.[A-Za-z*X]+([0-9]+)", aa_change)
        if match and "deletion" not in effect_text and "insertion" not in effect_text:
            aa_pos = int(match.group(1))
        else:
            aa_pos = None

    effect_data = {
        "gene": None if is_missing(row.get("gene")) else str(row["gene"]),
        "gene_id": gene_id,
        "tcpt_id": tcpt_id,
        "strand": strand,
        "nt_change": nt_change,
        "aa_change": aa_change,
        "aa_pos": aa_pos,
        "major_conseq": major_consequence,
        "all_conseqs": consequences,
        "funcvep": optional_float(row.get("funcvep_score")),
        "phyloP100way": optional_float(row.get("phylop")),
        "is_canonical": is_canonical,
    }
    frequency_data = {
        "popmax": optional_float(row.get("grpmax")) or 0.0,
        "total_hom_ac": optional_int(row.get("nhomalt"), default=0),
    }
    return genomic_id, effect_data, frequency_data


def _new_variant(row, config, repository):
    key, effects, frequency = build_effect_data(row, repository)
    enabled = pangolin.scoring_enabled(config)
    if enabled:
        effects["pangolin"] = optional_float(row.get("pangolin"))
    return Variant(
        key,
        effects,
        frequency,
        config.predictor,
        repository,
        pangolin_enabled=enabled,
        pangolin_bp4_max=config.pangolin_bp4_max,
        pangolin_pp3_min=config.pangolin_pp3_min,
    )


def _evaluate(row, config: RunConfig, repository: Repository):
    variant = _new_variant(row, config, repository)
    switches = (not config.activate_pm2, not config.activate_pp5_bp6)
    if config.cache_path:
        try:
            assessment, evidence = collect_evidence(variant, config.predictor)
            finish_assessment(assessment, evidence, *switches)
            return variant, evidence
        except CacheContractError:
            # A partially evaluated Variant is mutable. Retry with a clean object.
            variant = _new_variant(row, config, repository)
    variant.classify(None, *switches)
    return variant, None


def classify_one(row: dict, config: RunConfig, repository: Repository) -> dict:
    """Isolate row errors. A failed row cannot enter the evidence cache."""
    start = time.perf_counter()
    result = {"__row_index": row["__row_index"], "annotation_id": row["annotation_id"]}
    try:
        variant, evidence = _evaluate(row, config, repository)
        pct, basis = variant.protein_loss
        result.update(
            ACMG_class=variant.ACMG_classification,
            ACMG_score=variant.ACMG_score,
            ACMG_criteria=str(variant.ACMG_criteria)
            if variant.ACMG_criteria is not None
            else None,
            ACMG_flags=str(variant.ACMG_flags) if variant.ACMG_flags is not None else None,
            ACMG_probability=variant.post_prob,
            AAVC_status="ok",
            AAVC_error=None,
            protein_loss_pct=pct,
            protein_loss_basis=basis,
        )
        if evidence is not None:
            result["__cache_evidence"] = evidence
    except Exception as exc:  # noqa: BLE001 - legacy per-row isolation
        detail = f"{type(exc).__name__}: {exc}"
        if config.debug:
            detail += "\n" + traceback.format_exc()
        result.update(
            AAVC_status="error",
            AAVC_error=detail,
            protein_loss_pct=None,
            protein_loss_basis="error",
        )
    result["AAVC_seconds"] = round(time.perf_counter() - start, 4)
    return result
