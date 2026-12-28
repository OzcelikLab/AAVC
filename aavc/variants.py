"""Variant identifiers, raw list input and prepared annotation tables.

The public functions keep the input and DataFrame contracts of the original
AAVC CLI. They do not perform liftover, allele alignment or transcript selection.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pandas as pd

from .pangolin import validate_prepared

FUNCVEP_SCORE_COLUMNS = {
    "funcvep_cte": "FuncVEP_CTE",
    "funcvep_cti": "FuncVEP_CTI",
    "funcvep_sp": "FuncVEP_SP",
}
FUNCVEP_MODEL_ALIASES = {
    alias: canonical
    for canonical in FUNCVEP_SCORE_COLUMNS
    for alias in (
        canonical.split("_", 1)[1],
        canonical,
        canonical.replace("_", "-"),
        canonical.replace("_", ""),
    )
}

CHROMOSOME_ORDER = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24, "MT": 25}
_COORDS = ["CHROM", "POS", "REF", "ALT"]
_RAW_COLUMNS = [*_COORDS, "input_order", "input_variant", "id"]
_PREPARED_REQUIRED = frozenset(
    {
        "gene",
        "ensg_id",
        "enst_id",
        "nt_change",
        "aa_change",
        "effect",
        "funcvep_score",
        "pangolin",
        "phylop",
        "grpmax",
        "nhomalt",
    }
)
_COMPACT = re.compile(
    r"^(?:chr)?(?P<chrom>[0-9]{1,2}|X|Y|M|MT)"
    r"[-:](?P<pos>[0-9]+)"
    r"[-:](?P<ref>[ACGTN]+|[.])"
    r"[-:](?P<alt>[ACGTN,]+|[.])$",
    re.IGNORECASE,
)
_MISSING = frozenset({"", ".", "NA", "NAN", "NONE", "NULL"})


def is_missing(value: Any) -> bool:
    if value is None:
        return True
    if isinstance(value, str):
        return value.strip().upper() in _MISSING
    try:
        if pd.isna(value):
            return True
    except (TypeError, ValueError):
        pass
    return str(value).strip().upper() in _MISSING


def optional_float(value: Any) -> float | None:
    return None if is_missing(value) else float(value)


def optional_int(value: Any, default: int = 0) -> int:
    return default if is_missing(value) else int(float(value))


def safe_json(value: Any) -> str | None:
    if value is None:
        return None
    try:
        return json.dumps(value, sort_keys=True, default=str)
    except (TypeError, ValueError):
        return str(value)


def normalize_bool(value: Any) -> bool:
    if isinstance(value, (bool, int, float)):
        return bool(value)
    return str(value).strip().lower() in {"1", "true", "t", "yes", "y"}


def normalize_funcvep_model(value: str) -> str:
    try:
        return FUNCVEP_MODEL_ALIASES[str(value or "funcvep_cte").strip().lower()]
    except KeyError as exc:
        allowed = ", ".join(sorted(FUNCVEP_SCORE_COLUMNS))
        raise argparse.ArgumentTypeError(
            f"unknown FuncVEP model {value!r}. Choose one of {allowed}"
        ) from exc


def normalize_chromosome(value: Any) -> str:
    chrom = str(value).strip().upper().removeprefix("CHR")
    if chrom == "M":
        chrom = "MT"
    if chrom not in CHROMOSOME_ORDER:
        raise ValueError(f"Unsupported chromosome: {value!r}")
    return chrom


def normalize_chromosome_or_none(value: Any) -> str | None:
    try:
        return normalize_chromosome(value)
    except (TypeError, ValueError):
        return None


def normalize_gene_id(value: Any) -> str | None:
    return None if is_missing(value) else str(value).strip().partition(".")[0]


def genomic_id(chrom: Any, pos: Any, ref: Any, alt: Any) -> str:
    return f"{normalize_chromosome(chrom)}-{int(pos)}-{str(ref).upper()}-{str(alt).upper()}"


def parse_variant_string(value: str) -> tuple[str, int, str, str] | None:
    """Parse compact IDs. The legacy compact representation uses '.' for an empty allele."""
    match = _COMPACT.fullmatch(value.strip())
    if match is None:
        return None
    return (
        normalize_chromosome(match["chrom"]),
        int(match["pos"]),
        match["ref"].upper(),
        match["alt"].upper(),
    )


def _parse_fields(fields: list[str]) -> tuple[str, int, str, str] | None:
    # Compact identifiers are also used as the marker ID in BIM files.
    for candidate in fields[:2]:
        parsed = parse_variant_string(candidate)
        if parsed is not None:
            return parsed

    if len(fields) >= 4 and fields[1].isdigit():
        # A VCF has an extra ID between POS and REF.
        allele_index = 2 if len(fields) == 4 else 3
        try:
            return (
                normalize_chromosome(fields[0]),
                int(fields[1]),
                fields[allele_index].upper(),
                fields[allele_index + 1].upper(),
            )
        except ValueError:
            return None
    return None


VCF_HEADER = "#CHROM\tPOS\tID\tREF\tALT\t"
VCF_PLACEHOLDERS = frozenset({".", "*", "<NON_REF>", "<*>"})


def open_variant_input(path: Path):
    opener = gzip.open if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
    return opener(path, "rt", encoding="utf-8", errors="replace")


def iter_variant_records(
    path: Path, *, carriers=None
) -> Iterator[tuple[str, int, str, str, int, str]]:
    """Expand alternate alleles and assign stable input ordinals for VEP."""
    order = 0
    vcf = False
    with open_variant_input(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            if raw_line.startswith(VCF_HEADER):
                vcf = True
                if carriers is not None:
                    carriers.header(raw_line)
                continue
            line = raw_line.rstrip("\r\n") if vcf else raw_line.strip()
            if not line or line.startswith("#"):
                continue
            if vcf:
                collect = carriers is not None and carriers.samples
                fields = line.split("\t", -1 if collect else 5)
                if (
                    len(fields) < 6
                    or not fields[1].isdigit()
                    or fields[3] in {"", "."}
                    or "" in fields[4].split(",")
                ):
                    raise ValueError(f"Malformed VCF on line {line_number}")
                parsed = (
                    normalize_chromosome(fields[0]),
                    int(fields[1]),
                    fields[3].upper(),
                    fields[4].upper(),
                )
                if collect:
                    carriers.record(fields, line_number, *parsed[:3], parsed[3].split(","))
            else:
                fields = line.split(None, 5)
                parsed = _parse_fields(fields)
            if parsed is None:
                if line_number == 1 and any(
                    token.lower().lstrip("#") in {"chrom", "chr", "chromosome", "id"}
                    for token in fields[:2]
                ):
                    continue
                raise ValueError(
                    f"Could not parse variant on line {line_number}. "
                    "Use chr:pos:ref:alt, chr-pos-ref-alt, CHROM POS REF ALT, or VCF. "
                    "For empty alleles, use '.' (for example 1-942451-T-.)."
                )
            chrom, pos, ref, alt_text = parsed
            if ref == ".":
                ref = "-"
            for alt in alt_text.split(","):
                if vcf and alt in VCF_PLACEHOLDERS:
                    continue
                if alt == ".":
                    alt = "-"
                if ref == "-" and alt == "-":
                    raise ValueError(
                        f"Line {line_number} has neither a reference nor alternate allele"
                    )
                yield chrom, pos, ref, alt, order, line
                order += 1
    if not order:
        raise ValueError(f"No variants were found in {path}")


def read_variant_list(path: Path) -> pd.DataFrame:
    """Read the original rows in source order, including duplicate alleles."""
    return pd.DataFrame.from_records(
        (
            (chrom, pos, ref, alt, order, line, f"{chrom}-{pos}-{ref}-{alt}")
            for chrom, pos, ref, alt, order, line in iter_variant_records(path)
        ),
        columns=_RAW_COLUMNS,
    )


def deduplicate_transcripts(frame: pd.DataFrame, *, conflict_message: str) -> pd.DataFrame:
    """Keep the first annotation per allele/gene. A different ENST is an error."""
    keys = ["id", "ensg_id"]
    repeated = frame.duplicated(keys, keep=False)
    if not repeated.any():
        return frame
    counts = frame.loc[repeated].groupby(keys, dropna=False)["enst_id"].nunique(dropna=True)
    conflicts = counts[counts > 1]
    if not conflicts.empty:
        raise ValueError(f"{conflict_message}; examples: {list(conflicts.index[:5])}")
    return frame.drop_duplicates(keys, keep="first").reset_index(drop=True)


def finalize_prepared_frame(frame: pd.DataFrame, predictor: str) -> pd.DataFrame:
    """Normalize identity and annotation order without replacing user-supplied fields."""
    missing = sorted(_PREPARED_REQUIRED.difference(frame.columns))
    if missing:
        raise ValueError("Prepared table is missing columns: " + ", ".join(missing))

    result = frame.copy()
    result.index = pd.RangeIndex(len(result))
    result["CHROM"] = result["CHROM"].map(normalize_chromosome)
    result["POS"] = pd.to_numeric(result["POS"], errors="raise").astype(int)
    result["REF"] = result["REF"].astype(str).str.upper()
    result["ALT"] = result["ALT"].astype(str).str.upper()
    result["ensg_id"] = result["ensg_id"].map(normalize_gene_id)
    result["enst_id"] = result["enst_id"].astype(str).map(lambda value: value.partition(".")[0])
    result["id"] = [
        f"{chrom}-{pos}-{ref}-{alt}"
        for chrom, pos, ref, alt in zip(
            result["CHROM"], result["POS"], result["REF"], result["ALT"], strict=True
        )
    ]
    if result["ensg_id"].isna().any():
        result = result.loc[result["ensg_id"].notna()].copy()
    result["annotation_id"] = result["id"] + "-" + result["ensg_id"].astype(str)
    result = deduplicate_transcripts(
        result, conflict_message="Prepared input contains multiple ENSTs for the same ID+ENSG"
    )
    result["funcvep_model"] = FUNCVEP_SCORE_COLUMNS[predictor]
    result["__row_index"] = result.index.astype(int)
    if list(result.columns[:4]) == _COORDS:
        return result
    return result[[*_COORDS, *(c for c in result.columns if c not in _COORDS)]]


def read_prepared_table(
    path: Path, predictor: str, *, reload_funcvep: bool = False
) -> pd.DataFrame:
    """Read a transcript-level TSV. Untagged legacy scores are CTE only."""
    (frame,) = iter_prepared_frames(path, predictor, None, reload_funcvep=reload_funcvep)
    return frame


def iter_prepared_frames(
    path: Path, predictor: str, size: int | None, *, reload_funcvep: bool = False
) -> Iterator[pd.DataFrame]:
    """Validate model tags across the whole table, allowing gaps within a block."""
    score_column = FUNCVEP_SCORE_COLUMNS[predictor]
    tags: set[str] | None = None
    mismatch = (
        "Prepared FuncVEP model does not match --predictor; "
        "supply --funcvep-path to reload scores"
    )
    # Parse only Pangolin scores separately. Default TSV parsing can round a
    # value just above the low cutoff down to it.
    score_types = dict.fromkeys(("pangolin", "pangolin_gain_score", "pangolin_loss_score"), str)
    with pd.read_csv(
        path, sep="\t", low_memory=False, chunksize=size, iterator=True, dtype=score_types
    ) as reader:
        for frame in reader:
            if reload_funcvep:
                frame["funcvep_score"] = None
            elif score_column in frame.columns:
                # Explicit model columns take precedence over stale generic scores.
                frame["funcvep_score"] = frame[score_column]
            else:
                if "funcvep_model" in frame.columns:
                    if tags is None:
                        tags = set()
                    tags.update(frame["funcvep_model"].dropna().astype(str).unique())
                    if len(tags) > 1 or (
                        tags and normalize_funcvep_model(next(iter(tags))) != predictor
                    ):
                        raise ValueError(mismatch)
                elif predictor != "funcvep_cte":
                    raise ValueError(
                        "Untagged prepared scores are legacy CTE only; supply --funcvep-path for CTI/SP"
                    )
                if "funcvep_score" not in frame.columns and "predictor" in frame.columns:
                    frame.rename(columns={"predictor": "funcvep_score"}, inplace=True)
            if len(frame.columns) < 4:
                raise ValueError("Prepared input needs four leading genomic coordinate columns")
            frame.rename(
                columns=dict(zip(frame.columns[:4], _COORDS, strict=False)), inplace=True
            )
            validate_prepared(frame)
            frame = finalize_prepared_frame(frame, predictor)
            yield frame
            del frame
    if tags is not None and not tags:
        raise ValueError(mismatch)
