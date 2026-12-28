"""Annotate processed GRCh38 ClinVar alleles using offline, all-transcript VEP.

Match the gene and transcript IDs from notebook 01, including noncoding
transcripts. Picking one transcript per gene can omit the required transcript.
"""

import argparse
import os
import re
import subprocess
import sys
import tempfile
from contextlib import closing
from pathlib import Path

import duckdb
import pandas as pd

from aavc import references, vep
from aavc.notation import Query
from aavc.variants import VCF_HEADER, normalize_chromosome, open_variant_input

_FIELDS = ("Allele", "Consequence", "Gene", "Feature_type", "Feature", "HGVSc", "HGVSp")
# A descriptive consequence flag only. AAVC evaluates PVS1 separately.
_PLOF = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"}
_BATCH = 50_000


def _publish(src, dst):
    # Reserve a previously unused destination even on drives without hard links.
    with dst.open("xb"):
        pass
    try:
        os.replace(src, dst)
    except BaseException:
        dst.unlink(missing_ok=True)
        raise


def _write_input(processed, path):
    """Keep biallelic VCF anchors and genomic coordinates unchanged."""
    with closing(duckdb.connect()) as db:
        db.read_parquet(str(processed)).create_view("processed")
        total, invalid = db.execute("""
            SELECT count(*), count(*) FILTER (WHERE assembly IS DISTINCT FROM 'GRCh38'
                OR NOT regexp_full_match(coalesce(chr, ''), '[1-9]|1[0-9]|2[0-2]|X|Y|MT')
                OR coalesce(pos, 0) <= 0 OR ref = alt
                OR NOT regexp_full_match(coalesce(ref, ''), '[ACGT]+')
                OR NOT regexp_full_match(coalesce(alt, ''), '[ACGT]+')
                OR variant_id IS DISTINCT FROM concat_ws('-', chr, pos, ref, alt))
            FROM processed
        """).fetchone()
        if not total or invalid:
            raise ValueError(f"Expected nonempty GRCh38 input, found {invalid} invalid rows")
        rows = db.execute("""
            SELECT DISTINCT chr, pos, ref, alt FROM processed
            ORDER BY try_cast(chr AS INTEGER), chr, pos, ref, alt
        """)
        count = 0
        with path.open("x", encoding="utf-8", newline="\n") as output:
            output.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
            output.write(VCF_HEADER + "QUAL\tFILTER\tINFO\n")
            while batch := rows.fetchmany(_BATCH):
                count += len(batch)
                for chrom, pos, ref, alt in batch:
                    output.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n")
        return count


def annotate(processed, output, *, vep_path, cache_dir, fasta, forks):
    """Run the installed AAVC VEP launcher without transcript picking."""
    if output.exists():
        raise FileExistsError(f"Choose a new VEP output path: {output}")
    if not output.name.endswith((".vcf", ".vcf.gz")):
        raise ValueError("VEP output must end in .vcf or .vcf.gz")
    if forks < 1:
        raise ValueError("VEP forks must be positive")
    launcher = vep.find_vep_executable(vep_path)
    fasta = fasta or vep.detect_fasta(cache_dir, "GRCh38")
    if not fasta or not fasta.is_file():
        raise FileNotFoundError("Supply the matching GRCh38 FASTA with --fasta")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".clinvar-vep-") as work:
        source = Path(work) / "input.vcf"
        target = Path(work) / (
            "annotated.vcf.gz" if output.suffix == ".gz" else "annotated.vcf"
        )
        count = _write_input(processed, source)
        print(f"Annotating {count:,} distinct GRCh38 alleles...", flush=True)
        cmd = [
            str(launcher.resolve()),
            "--offline",
            "--cache",
            "--assembly",
            "GRCh38",
            "--species",
            "homo_sapiens",
            "--dir_cache",
            str(cache_dir),
            "--fasta",
            str(fasta),
            "--input_file",
            str(source),
            "--format",
            "vcf",
            "--output_file",
            str(target),
            "--vcf",
            "--hgvs",
            "--canonical",
            "--mane_select",
            "--symbol",
            "--numbers",
            "--flag_pick_allele_gene",
            "--pick_order",
            vep.PICK_ORDER,
            "--buffer_size",
            "5000",
            "--allele_number",
            "--fields",
            ",".join((*_FIELDS, "ALLELE_NUM", "PICK")),
            "--fork",
            str(forks),
            "--no_stats",
        ]
        if output.suffix == ".gz":
            cmd.extend(["--compress_output", "gzip"])
        subprocess.run(cmd, check=True)
        with open_variant_input(target) as handle:
            _header(handle)
            if not next(handle, "").strip():
                raise ValueError("VEP produced an empty VCF")
        _publish(target, output)


def _header(handle):
    fields = None
    for number, line in enumerate(handle, 1):
        if line.startswith(VCF_HEADER):
            if not fields or len(set(fields)) != len(fields) or set(_FIELDS) - set(fields):
                raise ValueError(f"Expected a VEP CSQ header with {', '.join(_FIELDS)}")
            return number, fields
        if not line.startswith("##"):
            break
        if line.startswith(("##reference=", "##VEP=", "##assembly=")) and re.search(
            r"GRCh(?!38)\d+|hg(?!38)\d+", line, re.I
        ):
            raise ValueError("The VEP VCF header indicates a different assembly than GRCh38")
        fields = vep.extract_csq_fields(line) or fields
    raise ValueError("Missing VEP VCF #CHROM header")


def _changes(csq, enst, line):
    """Match classification.build_effect_data for coding substitutions and PS1/PM5."""
    raw = csq["HGVSc"]
    if ":" in raw and raw.split(":", 1)[0].partition(".")[0] != enst:
        raise ValueError(f"HGVSc transcript disagrees with Feature on VCF line {line}")
    nt = vep._strip_hgvs(raw, "c.")
    if nt and not nt.startswith("n."):
        nt = "c." + Query.convert_nt_notation(nt)
    # Keep an intronic offset or UTR sign. Use the first coordinate for a range.
    start = re.match(r"[cn]\.[ACGT]?([*-]?\d+(?:[+-]\d+)?)", nt or "")
    aa = vep._strip_hgvs(csq["HGVSp"], "p.")
    if aa:
        aa = "p." + Query.convert_aa_notation(aa)
    residue = re.match(r"p\.[A-Za-z*]+(\d+)", aa or "")
    if "deletion" in csq["Consequence"] or "insertion" in csq["Consequence"]:
        residue = None
    return nt, start[1] if start else None, aa, residue[1] if residue else None


def _entries(line, number, fields, eligible):
    columns = line.rstrip("\r\n").split("\t", 8)
    if len(columns) < 8:
        raise ValueError(f"Malformed VCF line {number}")
    chrom, pos, _, ref, alt, _, _, info = columns[:8]
    chrom, ref, alts = normalize_chromosome(chrom), ref.upper(), alt.upper().split(",")
    if not ref or "" in alts or not pos.isdecimal() or int(pos) < 1:
        raise ValueError(f"Malformed VCF allele on line {number}")
    text = vep.parse_info_field(info).get("CSQ")
    if not text or text == ".":
        return
    for entry in text.split(","):
        values = entry.split("|")
        if len(values) != len(fields):
            raise ValueError(f"Malformed CSQ on VCF line {number}")
        csq = dict(zip(fields, values, strict=True))
        ensg = csq["Gene"].partition(".")[0]
        enst = csq["Feature"].partition(".")[0]
        if csq["Feature_type"] != "Transcript" or (ensg, enst) not in eligible:
            continue
        alt = vep._csq_alt(csq, ref, alts, number, True)
        valid = {alt, vep._minimal_alt(ref, alt)}
        if ref[0] == alt[0]:
            valid.add(alt[1:] or "-")
        if csq["Allele"].upper() not in valid:
            raise ValueError(f"CSQ Allele disagrees with ALT on VCF line {number}")
        effect = csq["Consequence"]
        if effect in ("", "."):
            continue
        terms = set(effect.split("&"))
        yield (
            f"{chrom}-{int(pos)}-{ref}-{alt}",
            ensg,
            enst,
            effect,
            *_changes(csq, enst, number),
            int(bool(terms & _PLOF)),
            int("missense_variant" in terms),
        )


def _insert(db, rows):
    frame = pd.DataFrame.from_records(rows)
    db.register("_clinvar_vep_frame", frame)
    try:
        db.execute("INSERT INTO _clinvar_vep_rows SELECT * FROM _clinvar_vep_frame")
    finally:
        db.unregister("_clinvar_vep_frame")
    rows.clear()


def load_effects(db, vcf):
    """Create temporary effects keyed by (variant_id, ensg, enst) in processed.

    Unmatched pairs stay absent, so a left join preserves the original record
    with NULL consequence fields. A conflicting duplicate is a build error.
    """
    eligible = set(db.execute("SELECT DISTINCT ensg, enst FROM processed").fetchall())
    db.execute("""
        CREATE TEMP TABLE _clinvar_vep_rows (
            variant_id VARCHAR, ensg VARCHAR, enst VARCHAR, effect VARCHAR,
            nt_change VARCHAR, nt_pos VARCHAR, aa_change VARCHAR, aa_pos VARCHAR,
            is_pLOF BIGINT, is_missense BIGINT
        )
    """)
    rows, records = [], 0
    try:
        with open_variant_input(vcf) as handle:
            header_number, fields = _header(handle)
            for number, line in enumerate(handle, header_number + 1):
                if not line.strip():
                    continue
                records += 1
                rows.extend(_entries(line, number, fields, eligible))
                if len(rows) >= _BATCH:
                    _insert(db, rows)
            if rows:
                _insert(db, rows)
        if not records:
            raise ValueError("VEP VCF has no records")
        db.execute("""
            CREATE TEMP TABLE effects AS SELECT DISTINCT r.*
            FROM _clinvar_vep_rows r SEMI JOIN processed USING (variant_id, ensg, enst)
        """)
        conflict = db.execute("""
            SELECT variant_id, ensg, enst FROM effects
            GROUP BY ALL HAVING count(*) > 1 LIMIT 1
        """).fetchone()
        if conflict:
            db.execute("DROP TABLE effects")
            raise ValueError(f"Conflicting VEP consequences for {conflict}")
        counts = db.execute("""
            SELECT (SELECT count(*) FROM processed) AS processed_pairs,
                   count(*) AS matched_pairs, count(*) FILTER (is_missense = 1) AS missense_pairs,
                   count(*) FILTER (is_missense = 1 AND
                       (nt_change IS NULL OR aa_change IS NULL OR aa_pos IS NULL))
                       AS missense_missing_hgvs,
                   count(*) FILTER (is_pLOF = 1) AS plof_pairs,
                   (SELECT count(*) FROM _clinvar_vep_rows
                       SEMI JOIN processed USING (variant_id, ensg, enst)) - count(*)
                       AS duplicate_annotations
            FROM effects
        """)
        report = dict(zip((c[0] for c in counts.description), counts.fetchone(), strict=True))
        report["vcf_records"] = records
        report["unmatched_pairs"] = report["processed_pairs"] - report["matched_pairs"]
        return report
    finally:
        db.execute("DROP TABLE _clinvar_vep_rows")


def compact(processed, vcf, output):
    """Save matched allele–gene pairs and their transcript effects in Parquet."""
    if output.exists():
        raise FileExistsError(f"Choose a new effects output path: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with (
        closing(duckdb.connect(config={"threads": 4})) as db,
        tempfile.TemporaryDirectory(dir=output.parent) as work,
    ):
        db.read_parquet(str(processed)).create_view("processed")
        counts = load_effects(db, vcf)
        print(counts, flush=True)
        if not counts["matched_pairs"]:
            raise ValueError("No matching transcript annotations")
        target = Path(work) / "effects.parquet"
        db.execute(
            """
            COPY (SELECT *, $2 AS processed_sha256, $3 AS vep_sha256
                  FROM effects ORDER BY variant_id, ensg)
            TO $1 (FORMAT PARQUET, COMPRESSION ZSTD)
        """,
            [str(target), references.checksum(processed), references.checksum(vcf)],
        )
        _publish(target, output)
        print("Wrote matched effects to", output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("processed", type=Path, help="clinvar_processed.parquet from notebook 01")
    parser.add_argument(
        "output", type=Path, help="VEP output VCF or an existing VCF with --reuse-vcf"
    )
    parser.add_argument("--vep-path", type=Path)
    parser.add_argument("--vep-cache-dir", type=Path, default=Path.home() / ".vep")
    parser.add_argument("--fasta", type=Path)
    parser.add_argument("--vep-forks", type=int, default=4)
    parser.add_argument("--compact", type=Path, help="Also save a small effects Parquet")
    parser.add_argument("--reuse-vcf", action="store_true", help="Only compact existing VCF")
    args = parser.parse_args()
    if args.reuse_vcf and not args.compact:
        parser.error("--reuse-vcf requires --compact")
    try:
        if not args.reuse_vcf:
            annotate(
                args.processed,
                args.output,
                vep_path=args.vep_path,
                cache_dir=args.vep_cache_dir,
                fasta=args.fasta,
                forks=args.vep_forks,
            )
        if args.compact:
            compact(args.processed, args.output, args.compact)
    except (OSError, EOFError, ValueError, duckdb.Error, subprocess.CalledProcessError) as exc:
        print(f"ClinVar VEP annotation failed: {exc}", file=sys.stderr)
        return 2
    print("VEP file", args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
