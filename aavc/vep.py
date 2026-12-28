"""Offline VEP launcher and VCF adapter for one ENST per allele and ENSG.

Normalizing the VEP output happens before annotating or caching any result.
The optional source map keeps input-history signatures for the cache, including
aliases that result in a single transcript annotation after deduplication.
"""

from __future__ import annotations

import hashlib
import json
import logging
import re
import shutil
import subprocess
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .variants import (
    CHROMOSOME_ORDER,
    VCF_HEADER,
    VCF_PLACEHOLDERS,
    deduplicate_transcripts,
    is_missing,
    normalize_chromosome,
    normalize_chromosome_or_none,
    normalize_gene_id,
    open_variant_input,
)

LOG = logging.getLogger("aavc")
PICK_ORDER = "rank,mane_select,canonical,tsl,biotype,ccds,length"
_COLUMNS = (
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "gene",
    "ensg_id",
    "enst_id",
    "nt_change",
    "aa_change",
    "effect",
    "impact",
    "biotype",
    "mane_select",
    "canonical",
    "strand_vep",
    "id",
)
FALLBACK_CSQ_FIELDS = [
    "Allele",
    "Consequence",
    "IMPACT",
    "SYMBOL",
    "Gene",
    "Feature_type",
    "Feature",
    "BIOTYPE",
    "EXON",
    "INTRON",
    "HGVSc",
    "HGVSp",
    "cDNA_position",
    "CDS_position",
    "Protein_position",
    "Amino_acids",
    "Codons",
    "Existing_variation",
    "DISTANCE",
    "STRAND",
    "FLAGS",
    "SYMBOL_SOURCE",
    "HGNC_ID",
    "CANONICAL",
    "PICK",
    "MANE_SELECT",
    "MANE_PLUS_CLINICAL",
]


def write_vep_input(variants: pd.DataFrame, path: Path) -> None:
    """Emit sorted Ensembl six-column input and preserve the raw input ordinals."""
    columns = ["CHROM", "POS", "REF", "ALT", "input_order", "input_variant"]
    # The cached path has already sorted its misses. Avoid copying those
    # frames and avoid adding a temporary rank column for the uncached path.
    rank = variants["CHROM"].map(CHROMOSOME_ORDER)
    order = np.lexsort((variants["input_order"], variants["POS"], rank))
    ordered = variants if np.all(order[:-1] < order[1:]) else variants.iloc[order]
    with path.open("w", encoding="utf-8") as handle:
        for chrom, pos, ref, alt, index, original in zip(
            *(ordered[col] for col in columns), strict=True
        ):
            ref, alt, pos = str(ref).upper(), str(alt).upper(), int(pos)
            if ref == "-" and alt == "-":
                raise ValueError(f"Variant {original!r} has two empty alleles")
            # An insertion precedes POS and therefore ends at POS - 1.
            end = pos - 1 if ref == "-" else pos + len(ref) - 1
            handle.write(f"{chrom}\t{pos}\t{end}\t{ref}/{alt}\t+\taavc_{int(index)}\n")


def find_vep_executable(explicit: Path | None) -> Path:
    if explicit is not None:
        if not explicit.is_file():
            raise FileNotFoundError(f"VEP executable not found: {explicit}")
        return explicit
    launcher = Path.home() / "ensembl-vep" / "vep"
    if launcher.is_file():
        return launcher.resolve()
    executable = shutil.which("vep")
    if executable and Path(executable).is_file():
        return Path(executable).resolve()
    raise FileNotFoundError(
        "Could not find Ensembl VEP. Install it, put `vep` on PATH, or use --vep-path."
    )


def detect_fasta(cache_dir: Path, assembly: str) -> Path | None:
    """Pick the highest cached VEP release for this assembly."""
    pattern = f"homo_sapiens/*_{assembly}/Homo_sapiens.{assembly}.dna.toplevel.fa.gz"
    releases = list(cache_dir.glob(pattern))
    if not releases:
        return None

    def version_key(path: Path) -> int:
        match = re.search(r"/(\d+)_" + re.escape(assembly) + r"/", path.as_posix())
        return int(match.group(1)) if match else -1

    # Preserve the old last-match behavior for equal versions.
    return max(reversed(releases), key=version_key)


def run_vep(
    input_vcf: Path,
    output_vcf: Path,
    vep_path: Path,
    cache_dir: Path,
    fasta_path: Path | None,
    forks: int,
    assembly: str,
    extra_args: Sequence[str],
) -> None:
    """Run VEP offline with one selected transcript per allele and gene."""
    command = [
        str(vep_path),
        "--assembly",
        assembly,
        "--cache",
        "--offline",
        "--species",
        "homo_sapiens",
        "--dir_cache",
        str(cache_dir),
        "--input_file",
        str(input_vcf),
        "--format",
        "ensembl",
        "--output_file",
        str(output_vcf),
        "--vcf",
        "--force_overwrite",
        "--canonical",
        "--mane_select",
        "--hgvs",
        "--symbol",
        "--numbers",
        "--pick_allele_gene",
        "--pick_order",
        PICK_ORDER,
        "--fork",
        str(forks),
        "--buffer_size",
        "5000",
        "--no_stats",
    ]
    if fasta_path is not None:
        command.extend(["--fasta", str(fasta_path)])
    command.extend(extra_args)
    LOG.info("Running VEP with %d fork(s)", forks)
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    if completed.returncode != 0:
        raise RuntimeError(
            f"VEP failed with exit code {completed.returncode}:\n{completed.stderr.strip()}"
        )
    if not output_vcf.is_file():
        raise FileNotFoundError(f"VEP completed without creating {output_vcf}")


def extract_csq_fields(header_line: str) -> list[str] | None:
    if "ID=CSQ" not in header_line:
        return None
    match = re.search(r'Format:\s*([^">]+)', header_line)
    if not match:
        return None
    return [field.strip() for field in match.group(1).split("|")]


def parse_info_field(info: str) -> dict[str, str]:
    parsed = {}
    for item in info.split(";"):
        if item:
            key, _, value = item.partition("=")
            parsed[key] = value
    return parsed


def _strip_hgvs(value: Any, prefix: str) -> str | None:
    if is_missing(value):
        return None
    return str(value).split(":", 1)[-1].removeprefix(prefix) or None


def _transcript_entries(text: str, fields: Sequence[str]):
    """Yield eligible transcript annotations from the VCF consequence field."""
    for entry in text.split(","):
        values = entry.split("|")
        if len(values) < len(fields):
            values.extend([""] * (len(fields) - len(values)))
        csq = dict(zip(fields, values, strict=False))
        if csq.get("Feature_type", "") not in ("", "Transcript"):
            continue
        if not csq.get("Feature", "").startswith("ENST"):
            continue
        if csq.get("BIOTYPE", "") not in ("", "protein_coding"):
            continue
        ensg = normalize_gene_id(csq.get("Gene"))
        if ensg:
            yield csq, ensg


def _signature(row: tuple) -> str:
    # These values are plain Python strings, booleans, integers or None.
    # Compute the same stable JSON signature as the original cache, before
    # pandas conversion, avoiding an extra full pass over the result.
    payload = json.dumps(
        dict(zip(_COLUMNS, row, strict=True)),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
    )
    return hashlib.sha256(payload.encode()).hexdigest()


def parse_vep_vcf(
    path: Path, *, source_map=None, allow_empty=False, sign_sources=True
) -> pd.DataFrame:
    """Parse plain or gzip VEP output, retaining a unique record per variant and gene."""
    (frame,) = iter_vep_frames(
        path, None, source_map=source_map, allow_empty=allow_empty, sign_sources=sign_sources
    )
    return frame


def _minimal_alt(ref: str, alt: str) -> str:
    """VEP --minimal trims sequence shared by both ends of an allele."""
    start = 0
    end = min(len(ref), len(alt))
    while start < end and ref[start] == alt[start]:
        start += 1
    stop = 0
    while stop < end - start and ref[-stop - 1] == alt[-stop - 1]:
        stop += 1
    return alt[start : len(alt) - stop] or "-"


def _csq_alt(csq, ref, alts, line, has_header):
    """Resolve a VEP consequence against the original, one-based ALT list."""
    number = csq.get("ALLELE_NUM")
    numbered = None
    if number and number != ".":
        if not number.isdecimal() or not 1 <= int(number) <= len(alts):
            raise ValueError(f"Invalid CSQ ALLELE_NUM on VCF line {line}")
        numbered = alts[int(number) - 1]
    if len(alts) == 1:
        return alts[0]
    allele = csq.get("Allele", "").upper()
    matches = [
        alt
        for alt in alts
        if allele == alt
        or allele == _minimal_alt(ref, alt)
        or (ref[0] == alt[0] and allele == (alt[1:] or "-"))
    ]
    if numbered is not None:
        if matches and numbered not in matches:
            raise ValueError(f"CSQ Allele conflicts with ALLELE_NUM on VCF line {line}")
        return numbered
    if len(matches) == 1:
        return matches[0]
    if not has_header:
        # Legacy headerless VEP fragments do not contain named samples.
        return allele if allele in alts else alts[0]
    raise ValueError(
        f"Ambiguous or unmatched multiallelic CSQ on VCF line {line}. "
        "Reannotate with VEP --allele_number or use biallelic records."
    )


def iter_vep_frames(
    path: Path,
    size: int | None,
    *,
    source_map=None,
    allow_empty: bool = False,
    carriers=None,
    sign_sources=True,
) -> Iterator[pd.DataFrame]:
    """Stream eligible transcript records, retaining the CSQ header across blocks."""
    csq_fields = FALLBACK_CSQ_FIELDS
    rows = []
    emitted = False
    has_header = False
    with open_variant_input(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##"):
                csq_fields = extract_csq_fields(line) or csq_fields
                continue
            if line.startswith(VCF_HEADER):
                has_header = True
                if carriers is not None:
                    carriers.header(line)
                continue
            if line.startswith("#") or not line.strip():
                continue
            collect = carriers is not None and carriers.samples
            fields = line.rstrip("\r\n").split("\t", -1 if collect else 8)
            if len(fields) < 8:
                raise ValueError(f"Malformed VCF on line {line_number}")
            chrom, pos, source_id, ref, alleles, _, _, info = fields[:8]
            alternatives = alleles.upper().split(",")
            reference = ref.upper()
            if not reference or "" in alternatives:
                raise ValueError(f"Missing VCF REF or ALT on line {line_number}")
            if collect and (label := normalize_chromosome_or_none(chrom)) is not None:
                carriers.record(fields, line_number, label, int(pos), reference, alternatives)
            text = parse_info_field(info).get("CSQ")
            if not text:
                continue
            for csq, ensg in _transcript_entries(text, csq_fields):
                alt = _csq_alt(csq, reference, alternatives, line_number, has_header)
                if has_header and alt in VCF_PLACEHOLDERS:
                    continue
                chromosome, position = normalize_chromosome(chrom), int(pos)
                variant_id = f"{chromosome}-{position}-{reference}-{alt}"
                record = (
                    chromosome,
                    position,
                    reference,
                    alt,
                    csq.get("SYMBOL") or csq.get("Gene"),
                    ensg,
                    csq["Feature"].partition(".")[0],
                    _strip_hgvs(csq.get("HGVSc"), "c."),
                    _strip_hgvs(csq.get("HGVSp"), "p."),
                    csq.get("Consequence", ""),
                    csq.get("IMPACT", ""),
                    csq.get("BIOTYPE", ""),
                    csq.get("MANE_SELECT", ""),
                    csq.get("CANONICAL", "").upper() in {"YES", "1"},
                    csq.get("STRAND"),
                    variant_id,
                )
                rows.append(record)
                if source_map is not None:
                    source_map.setdefault(source_id, []).append(
                        (variant_id, ensg, _signature(record) if sign_sources else "")
                    )
                if len(rows) == size:
                    emitted = True
                    yield _selected_frame(rows)

    if rows:
        yield _selected_frame(rows)
    elif not emitted:
        if not allow_empty:
            raise ValueError(f"No protein-coding transcript annotations were found in {path}")
        yield pd.DataFrame()


def _selected_frame(rows: list[tuple]) -> pd.DataFrame:
    """Consume the buffer before handing a block to the annotation stage."""
    frame = pd.DataFrame.from_records(rows, columns=_COLUMNS)
    rows.clear()
    return deduplicate_transcripts(
        frame,
        conflict_message="VEP returned multiple transcripts for the same ID+ENSG despite --pick_allele_gene",
    )
