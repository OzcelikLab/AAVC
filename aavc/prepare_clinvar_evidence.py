"""Prepare allele–gene evidence for review, leaving the installed AAVC store unchanged."""

import argparse
import json
import platform
import re
import sys
import tempfile
from contextlib import closing
from datetime import datetime
from pathlib import Path

import duckdb

from . import references as ref
from .clinvar_effects import prepare_effects
from .clinvar_inheritance import build_inheritance, parent_has_ensg
from .clinvar_population import gene_summary, join_gnomad
from .variants import open_variant_input

# Keep the original transfer filename for both parent schemas.
OUTPUTS = {
    "clinvar_evidence.parquet": "evidence",
    "gene_candidates.parquet": "gene_candidates",
    "legacy_trans_audit.parquet": "legacy_trans_audit",
}


def _stats(db, query):
    result = db.execute(query)
    return dict(zip((c[0] for c in result.description), result.fetchone(), strict=True))


def _attach_parent(db, store, parent):
    version = ref.release_id(parent, store)
    doc = ref.manifest(version, store=store)
    folder = ref.release_directory(version, store)
    core = folder / "core.duckdb"
    gnomad = folder / "gnomad.parquet"
    if core.with_suffix(".duckdb.wal").exists():
        raise ValueError(f"Unexpected write-ahead log alongside {core}")
    hashes = {}
    for path in (core, gnomad):
        hashes[path.name] = ref.checksum(path)
        if hashes[path.name] != doc["files"][path.name]["sha256"]:
            raise ValueError(f"Parent SHA-256 mismatch for {path.name}")
    # ATTACH requires a string literal. Escape any apostrophes in the path.
    literal = str(core).replace("'", "''")
    db.execute(f"ATTACH '{literal}' AS legacy (READ_ONLY)")
    db.read_parquet(str(gnomad)).create_view("gnomad")
    profile = doc["profile"]
    return {
        "release_id": version,
        "intrans_source_release_id": profile.get("clinvar_update", {}).get(
            "intrans_source_release_id"
        ) or (profile.get("parent_release") if "clinvar_update" in profile else None) or version,
        "sha256": hashes,
        "clinvar_source": profile["core"]["tables"]["clinvar"].get("source")
        or profile["core"].get("source"),
        "gnomad_source_release": profile["parquet"]["gnomad"].get("source_release"),
    }


def _load_pairs(db, path, release):
    db.read_parquet(str(path)).create_view("processed")
    rows, invalid = db.execute("""
        SELECT count(*), count(*) FILTER (WHERE
            snapshot IS DISTINCT FROM ? OR assembly IS DISTINCT FROM 'GRCh38'
            OR NOT regexp_full_match(coalesce(chr, ''), '[1-9]|1[0-9]|2[0-2]|X|Y|MT')
            OR coalesce(pos, 0) <= 0 OR ref = alt
            OR NOT regexp_full_match(coalesce(ref, ''), '[ACGT]+')
            OR NOT regexp_full_match(coalesce(alt, ''), '[ACGT]+')
            OR variant_id IS DISTINCT FROM concat_ws('-', chr, pos, ref, alt)
            OR coalesce(variation_id, 0) <= 0 OR coalesce(allele_id, 0) <= 0
            OR coalesce(trim(gene), '') IN ('', '-', '.')
            OR NOT regexp_full_match(coalesce(ensg, ''), 'ENSG[0-9]+(_PAR_Y)?')
            OR NOT regexp_full_match(coalesce(enst, ''), 'ENST[0-9]+(_PAR_Y)?')
            OR coalesce(label, '') NOT IN ('P', 'LP', 'B', 'LB')
            OR right(label, 1) IS DISTINCT FROM binary_label
            OR coalesce(stars, 0) NOT BETWEEN 1 AND 4
            OR coalesce(n_genes, 0) < 1
        ) FROM processed
    """, [release]).fetchone()
    if not rows or invalid:
        raise ValueError(f"Check notebook 01 for {release}. Found {invalid} invalid pairs in {rows} rows")
    duplicate = db.execute("""
        SELECT variant_id, ensg FROM processed GROUP BY ALL HAVING count(*) > 1 LIMIT 1
    """).fetchone()
    if duplicate:
        raise ValueError(f"Repeated allele–gene key in notebook 01 output {duplicate}")
    return rows


def _check_origins(db, path):
    """Recover raw overlap before BioMart and submission filters can remove a gene."""
    with open_variant_input(path) as stream:
        for header_lines, line in enumerate(stream, start=1):
            if line.startswith("#CHROM\t"):
                break
            if line.startswith(("##reference=", "##assembly=")) and re.search(
                r"GRCh(?!38)\d+|hg(?!38)\d+", line, re.I
            ):
                raise ValueError("The raw ClinVar VCF indicates a different assembly than GRCh38")
        else:
            raise ValueError("Missing raw ClinVar VCF header")

    # Only the header lines are comments. With comment='#', DuckDB can
    # truncate an INFO value at a literal '#' and lose all subsequent tags.
    # Keep both identifiers until comparison so a changed ID is visible.
    db.execute(r"""
        CREATE TEMP TABLE raw_sites AS
        WITH vcf AS (
            SELECT try_cast(id AS BIGINT) AS variation_id,
                   concat_ws('-', chr, try_cast(pos AS BIGINT), upper(ref), upper(alt)) AS variant_id,
                   try_cast(regexp_extract(info, '(?:^|;)ALLELEID=([^;]+)', 1) AS BIGINT) AS allele_id,
                   nullif(nullif(regexp_extract(info, '(?:^|;)ORIGIN=([^;]+)', 1), ''), '.') AS origin,
                   regexp_extract(info, '(?:^|;)GENEINFO=([^;]+)', 1) AS genes,
                   regexp_matches(info, '#.*;(ALLELEID|GENEINFO|ORIGIN)=') AS hash_before_tag
            FROM read_csv(?, skip=?, header=false, comment='', delim='\t', quote='', auto_detect=false,
                          columns={'chr':'VARCHAR','pos':'VARCHAR','id':'VARCHAR','ref':'VARCHAR',
                                   'alt':'VARCHAR','qual':'VARCHAR','filter':'VARCHAR','info':'VARCHAR'})
            WHERE filter IN ('PASS', '.')
        )
        SELECT v.* FROM vcf v SEMI JOIN processed USING (variant_id)
    """, [str(path), header_lines])
    counts = _stats(db, """
        SELECT count(*) AS alleles, count(DISTINCT variation_id) AS ids,
               count(DISTINCT variant_id) AS variants, count(*) FILTER (contains(genes, '|')) AS overlaps,
               count(*) FILTER (hash_before_tag) AS inline_hash_before_tag
        FROM raw_sites
    """)
    # Match notebook 01's exact symbol extraction, including a bare symbol
    # in GENEINFO. One allele may legitimately have several retained genes.
    problems = db.execute("""
        SELECT p.variant_id, p.gene, p.variation_id, p.allele_id, p.ORIGIN,
               v.variation_id AS raw_id, v.allele_id AS raw_allele, v.origin AS raw_origin, v.genes,
               CASE WHEN v.variant_id IS NULL THEN 'allele missing from PASS or unfiltered VCF rows'
                    WHEN p.variation_id IS DISTINCT FROM v.variation_id THEN 'Variation ID'
                    WHEN p.allele_id IS DISTINCT FROM v.allele_id THEN 'ALLELEID'
                    WHEN p.ORIGIN IS DISTINCT FROM v.origin THEN 'ORIGIN'
                    WHEN NOT list_contains(list_transform(string_split(v.genes, '|'),
                             lambda entry: split_part(entry, ':', 1)), p.gene) THEN 'GENEINFO'
               END AS problem
        FROM processed p LEFT JOIN raw_sites v USING (variant_id)
        WHERE problem IS NOT NULL
        ORDER BY p.variant_id, p.gene LIMIT 3
    """).fetchall()
    if problems:
        details = [
            f"{key} {gene} ({reason})\n"
            f"  Processed ID={vid} ALLELEID={aid} ORIGIN={origin!r}\n"
            f"  VCF       ID={raw_id} ALLELEID={raw_aid} ORIGIN={raw_origin!r} GENEINFO={genes!r}"
            for key, gene, vid, aid, origin, raw_id, raw_aid, raw_origin, genes, reason in problems
        ]
        raise ValueError("Raw ClinVar mismatch. First examples\n" + "\n".join(details))
    for field, count in (("variant_id", "variants"), ("variation_id", "ids")):
        if counts["alleles"] != counts[count]:
            duplicate = db.execute(f"""
                SELECT {field}, count(*) FROM raw_sites GROUP BY 1 HAVING count(*) > 1
                ORDER BY 1 LIMIT 1
            """).fetchone()
            raise ValueError(f"Raw ClinVar duplicate {field}={duplicate[0]} ({duplicate[1]} rows)")
    db.execute("""
        CREATE TEMP TABLE raw_overlap AS
        SELECT variation_id FROM raw_sites WHERE contains(genes, '|')
    """)
    db.execute("DROP TABLE raw_sites")
    return counts


def _combine(db, rows):
    db.execute("""
        CREATE TEMP TABLE evidence AS
        SELECT p.chr, p.pos, p.variation_id AS id, p.ref, p.alt, p.gene,
               p.ensg AS ensg_id, v.effect, p.enst AS enst_id,
               v.nt_change, v.nt_pos, v.aa_change, v.aa_pos, v.is_pLOF, v.is_missense,
               (length(p.ref) <> length(p.alt))::BIGINT AS is_indel,
               i.is_denovo, i.is_intrans, p.label AS cls, p.stars::BIGINT AS star,
               p.variant_id, p.allele_id, p.label_source, p.CLNSIG, p.clinvar_stars,
               p.ORIGIN, p.origin_counts, p.n_genes, r.variation_id IS NOT NULL AS raw_overlap,
               i.denovo_status, i.intrans_status, g.gnomad_matched, g.maf, g.grpmax, g.nhomalt
        FROM processed p
        LEFT JOIN effects v USING (variant_id, ensg, enst)
        LEFT JOIN inheritance i USING (variant_id, ensg)
        LEFT JOIN population g USING (variant_id)
        LEFT JOIN raw_overlap r USING (variation_id)
    """)
    counts = _stats(db, """
        SELECT count(*) AS pairs, count(DISTINCT ensg_id) AS genes,
               count(*) FILTER (label_source = 'CLNSIG_fallback') AS fallback_pairs,
               count(*) FILTER (effect IS NULL) AS missing_effect,
               count(*) FILTER (effect IS NULL AND cls IN ('P','LP')) AS missing_plp_effect,
               count(*) FILTER (is_intrans = 1) AS intrans,
               count(*) FILTER (is_denovo = 1) AS denovo,
               count(*) FILTER (is_denovo = 1 AND raw_overlap) AS denovo_at_overlaps,
               count(*) FILTER (is_intrans = 1 AND is_denovo = 1) AS both_flags,
               count(*) FILTER (intrans_status IS NULL OR denovo_status IS NULL
                   OR gnomad_matched IS NULL) AS incomplete_joins
        FROM evidence
    """)
    if counts["pairs"] != rows or counts["incomplete_joins"]:
        raise ValueError(f"Evidence joins changed or lost input pairs. Expected {rows}, found {counts}")
    return counts


def _summarize_transfers(db, report):
    """Reconcile every positive parent key, including those no longer retained."""
    keyed = parent_has_ensg(db)
    denominator = "positive_pairs" if keyed else "positive_alleles"
    outcomes = "parent_positive_pairs" if keyed else "legacy_positive_alleles"
    pair_count = """
        , count(DISTINCT (chr, pos, ref, alt, ensg_id)) FILTER (is_intrans = 1) AS positive_pairs
    """ if keyed else ""
    old = _stats(db, f"""
        SELECT count(*) AS rows, count(*) FILTER (is_intrans = 1) AS positive_rows,
               count(DISTINCT (chr, pos, ref, alt)) FILTER (is_intrans = 1) AS positive_alleles
               {pair_count}
        FROM legacy.clinvar
    """)
    audit = dict(db.execute("""
        SELECT intrans_status, count(*) FROM legacy_trans_audit GROUP BY 1
    """).fetchall())
    if (sum(audit.values()) != old[denominator]
            or audit.get("legacy_positive", 0) != report["evidence"]["intrans"]):
        raise ValueError("In-trans audit disagrees with parent keys or transferred pairs")
    report["legacy"] = old
    report[outcomes] = audit


def _summarize(db, report):
    _summarize_transfers(db, report)
    for name, table, field in (
        ("classes", "evidence", "cls"),
        ("denovo_by_pair", "evidence", "denovo_status"),
        ("intrans_by_pair", "evidence", "intrans_status"),
        ("legacy_gene_resolution", "legacy_trans_audit", "gene_resolution"),
    ):
        report[name] = dict(db.execute(f"SELECT {field}, count(*) FROM {table} GROUP BY 1").fetchall())

    # Diagnose the historical meaning of id and is_indel without using either
    # field as a join key. Count old rows once, even at current overlaps.
    report["legacy_allele_conventions"] = _stats(db, """
        WITH sites AS (
            SELECT DISTINCT chr, pos, ref, alt, variation_id, allele_id FROM processed
        )
        SELECT count(*) AS overlapping_rows, count(c.id) AS rows_with_id,
               count(*) FILTER (c.id = s.variation_id) AS id_matches_variation_id,
               count(*) FILTER (c.id = s.allele_id) AS id_matches_allele_id,
               count(c.is_indel) AS rows_with_indel_flag,
               count(*) FILTER (c.is_indel <> (length(c.ref) <> length(c.alt))::BIGINT)
                   AS indel_disagreements
        FROM legacy.clinvar c JOIN sites s USING (chr, pos, ref, alt)
    """)
    report["gnomad"] = _stats(db, """
        SELECT count(*) AS alleles, count(*) FILTER (gnomad_matched) AS matched,
               count(*) FILTER (NOT gnomad_matched) AS unmatched,
               count(*) FILTER (gnomad_matched AND maf IS NULL) AS matched_missing_maf,
               count(*) FILTER (gnomad_matched AND grpmax IS NULL) AS matched_missing_grpmax,
               count(*) FILTER (gnomad_matched AND nhomalt IS NULL) AS matched_missing_nhomalt,
               count(*) FILTER (grpmax = 0) AS zero_grpmax FROM population
    """)
    report["gene_candidates"] = _stats(db, """
        SELECT count(*) AS genes, count(lof_perc) AS with_lof_perc, count(mis_perc) AS with_mis_perc,
               count(mocopav) AS with_frequency_candidate, count(*) FILTER (n_mocopav_ties > 1) AS tied,
               count(*) FILTER (mocopav IS NOT NULL AND nhomalt IS NULL) AS winner_missing_nhomalt,
               count(*) FILTER (n_plp_2star_missing_grpmax > 0) AS incomplete_frequency_coverage
        FROM gene_candidates
    """)
    report["parent_mapping"] = _stats(db, """
        WITH keys AS (SELECT DISTINCT ensg, enst FROM processed)
        SELECT count(*) AS gene_transcripts,
               (SELECT count(*) FROM keys k ANTI JOIN legacy.exons e
                 ON k.ensg = e.ensg_id AND k.enst = e.enst_id) AS absent_from_exons,
               (SELECT count(*) FROM keys k ANTI JOIN legacy.gene_metrics m
                 ON k.ensg = m.ensg_id AND k.enst = m.enst_id) AS absent_from_gene_metrics
        FROM keys
    """)
    # Check only the intersection with current ClinVar. Agreement cannot
    # establish which gnomAD source field was exported.
    report["parent_frequency_check"] = _stats(db, """
        WITH old AS (
            SELECT DISTINCT ensg_id, mocopav, freq_cutoff, nhomalt
            FROM legacy.gene_metrics WHERE mocopav IS NOT NULL AND freq_cutoff > 0
        )
        SELECT count(*) AS distinct_old_records,
               count(*) FILTER (p.gnomad_matched) AS comparable_ids,
               count(*) FILTER (abs(o.freq_cutoff - p.grpmax) < 1e-12) AS equal_grpmax,
               count(*) FILTER (abs(o.freq_cutoff - p.maf) < 1e-12) AS equal_maf,
               count(*) FILTER (o.nhomalt = p.nhomalt) AS equal_nhomalt
        FROM old o LEFT JOIN population p ON o.mocopav = p.variant_id
    """)
    warnings = report["review_notes"] = []
    if not report["evidence"]["intrans"]:
        warnings.append("No in-trans positives transferred. Check parent and key formats.")
    if not report["evidence"]["denovo"]:
        warnings.append("No reported de novo origins assigned. Check ORIGIN and SCV count formats.")
    if not report["gnomad"]["matched"]:
        warnings.append("No gnomAD matches. Check reference and allele representation.")
    if report["vep"]["unmatched_pairs"] or report["vep"]["missense_missing_hgvs"]:
        warnings.append("Review unmatched VEP pairs and incomplete missense annotations.")
    warnings.append("Confirm grpmax provenance and gene metric definitions before staging.")


def _export(db, output, work, report):
    hashes = {}
    for name, table in OUTPUTS.items():
        path = work / name
        db.execute(f"COPY {table} TO ? (FORMAT PARQUET, COMPRESSION ZSTD)", [str(path)])
        hashes[name] = ref.checksum(path)
    report["outputs_sha256"] = hashes
    summary = "review.json"
    (work / summary).write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    output.mkdir(exist_ok=True)
    # Publish only after checks pass. The review notebook verifies the hashes
    # in the last file so an interrupted replacement cannot silently mix runs.
    for name in (*OUTPUTS, summary):
        (work / name).replace(output / name)


def prepare(release, *, data=ref.ROOT / "data", store=ref.STORE, parent=None, threads=4):
    """Run the read-only joins and replace only this release's four review files."""
    if not re.fullmatch("[0-9]{8}", release) or threads < 1:
        raise ValueError("Use a YYYYMMDD release and a positive thread count")
    datetime.strptime(release, "%Y%m%d")
    folder = data / "processed/clinvar" / release
    processed = folder / "clinvar_processed.parquet"
    raw = data / "raw/clinvar" / release / f"clinvar_{release}.vcf.gz"
    annotations = data / "annotations/clinvar" / release
    vcf = annotations / "clinvar.vep.vcf.gz"
    compact = annotations / "clinvar_effects.parquet"
    output = folder / "evidence"
    for path in (processed, raw, vcf):
        if not path.is_file():
            raise FileNotFoundError(path)

    with (
        tempfile.TemporaryDirectory(dir=folder, prefix=".evidence-") as tmp,
        closing(duckdb.connect(config={"threads": threads, "temp_directory": tmp})) as db,
    ):
        print("Checking reference hashes and notebook 01 pairs...", flush=True)
        report = {
            "release": release, "stage": "review", "duckdb": duckdb.__version__,
            "python": platform.python_version(), "parent": _attach_parent(db, store, parent),
            "processed_sha256": ref.checksum(processed), "raw_vcf_sha256": ref.checksum(raw),
        }
        # Existing exports made before input provenance was recorded remain usable.
        provenance = folder / "clinvar_inputs.json"
        if provenance.exists():
            inputs = ref.read_json(provenance)
            if (inputs["release"] != release or inputs["processed_sha256"] != report["processed_sha256"]
                    or inputs["raw_vcf_sha256"] != report["raw_vcf_sha256"]):
                raise ValueError("The notebook input record disagrees with this VCF or Parquet")
            for key in ("submission_summary_sha256", "biomart_sha256"):
                if not ref.SHA.fullmatch(inputs[key]):
                    raise ValueError(f"Invalid notebook source hash for {key}")
                report[key] = inputs[key]
        rows = _load_pairs(db, processed, release)
        report["raw_for_retained_alleles"] = _check_origins(db, raw)
        print(f"Checking existing VEP annotations for {rows:,} pairs...", flush=True)
        report["vep"] = prepare_effects(db, vcf, compact, report["processed_sha256"])
        print("Joining gnomAD and evaluating inheritance evidence...", flush=True)
        join_gnomad(db)
        build_inheritance(db)
        report["evidence"] = _combine(db, rows)
        gene_summary(db)
        _summarize(db, report)
        _export(db, output, Path(tmp), report)

    for note in report["review_notes"]:
        print("Review:", note)
    print("Review files written to", output)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", help="ClinVar date in YYYYMMDD format")
    parser.add_argument("--parent", help="AAVC release name or full ID, defaults to CURRENT")
    parser.add_argument("--references", "--store", dest="store", type=Path, default=ref.STORE)
    parser.add_argument("--data", type=Path, default=ref.ROOT / "data")
    parser.add_argument("--threads", type=int, default=4)
    try:
        prepare(**vars(parser.parse_args()))
    except (OSError, EOFError, KeyError, ValueError, duckdb.Error, ref.ReferenceError) as exc:
        print(f"ClinVar evidence preparation failed: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

