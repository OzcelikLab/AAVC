"""Stage an inactive GRCh38 release from the checked ClinVar evidence Parquets.

The parent comes from review.json. Only a private copy of core.duckdb is
modified. The existing reference manager checks and publishes the five files.
"""

import argparse
import hashlib
import json
import re
import shutil
import sys
import tempfile
from contextlib import closing
from pathlib import Path

import duckdb

from . import references as ref
from .clinvar_population import gene_summary
from .repository import Repository

EVIDENCE = "clinvar_evidence.parquet"
GENES = "gene_candidates.parquet"
DERIVED = ("mis_perc", "lof_perc", "mocopav", "freq_cutoff", "nhomalt")


def _copy(source, target, expected):
    with target.open("xb") as stream:
        actual = ref.checksum(source, stream)
    ref.require(actual == expected, f"SHA-256 mismatch for {source.name}")


def _counts(db, sql):
    cursor = db.execute(sql)
    return dict(zip((c[0] for c in cursor.description), cursor.fetchone(), strict=True))


def _check_inputs(db, folder, review):
    for view, file in (("evidence", EVIDENCE), ("supplied", GENES)):
        literal = str(folder / file).replace("'", "''")
        db.execute(f"CREATE TEMP VIEW {view} AS FROM read_parquet('{literal}', hive_partitioning=false)")
    counts = _counts(db, """
        SELECT count(*) AS pairs, count(DISTINCT ensg_id) AS genes,
               count(*) FILTER (effect IS NULL) AS missing_effect,
               count(*) FILTER (effect IS NULL AND cls IN ('P','LP')) AS missing_plp_effect,
               count(*) FILTER (is_denovo = 1) AS denovo,
               count(*) FILTER (is_intrans = 1) AS intrans,
               count(*) FILTER (is_denovo = 1 AND is_intrans = 1) AS both_flags
        FROM evidence
    """)
    ref.require(counts["pairs"] and all(review["evidence"][k] == v for k, v in counts.items()),
                "Counts differ from review.json or evidence is empty")
    invalid = db.execute("""
        SELECT variant_id, ensg_id FROM evidence
        WHERE coalesce(chr, '') = '' OR coalesce(pos, 0) < 1
           OR coalesce(ref, '') = '' OR coalesce(alt, '') = '' OR ref = alt
           OR variant_id IS DISTINCT FROM concat_ws('-', chr, pos, ref, alt)
           OR coalesce(trim(ensg_id), '') = '' OR coalesce(trim(enst_id), '') = ''
           OR coalesce(cls, '') NOT IN ('P','LP','B','LB') OR coalesce(star, 0) NOT BETWEEN 1 AND 4
           OR is_denovo <> 1 OR is_intrans <> 1
           OR (cls IN ('B','LB') AND (is_denovo = 1 OR is_intrans = 1))
           OR (effect IS NULL AND (is_missense IS NOT NULL OR is_pLOF IS NOT NULL))
           OR (effect IS NOT NULL AND (coalesce(is_missense,-1) NOT IN (0,1)
                                  OR coalesce(is_pLOF,-1) NOT IN (0,1)))
        LIMIT 1
    """).fetchone()
    ref.require(not invalid, f"Invalid evidence for {invalid}")
    repeated = db.execute("""
        SELECT chr, pos, ref, alt, ensg_id FROM evidence
        GROUP BY ALL HAVING count(*) > 1 LIMIT 1
    """).fetchone()
    ref.require(not repeated, f"Duplicate ClinVar allele and gene {repeated}")

    # Reproduce the summaries from the allele evidence before using them.
    # This includes ties, withheld fractions and the winning allele's own nhomalt.
    gene_summary(db)
    differs = db.execute("""
        (SELECT * FROM gene_candidates EXCEPT ALL SELECT * FROM supplied)
        UNION ALL
        (SELECT * FROM supplied EXCEPT ALL SELECT * FROM gene_candidates)
        LIMIT 1
    """).fetchone()
    ref.require(not differs, "Step 03 gene candidates disagree with the evidence or current method")
    invalid = db.execute("""
        SELECT ensg_id FROM gene_candidates
        WHERE mocopav IS NOT NULL AND
              (nhomalt IS NULL OR nhomalt < 0 OR freq_cutoff IS NULL OR
               NOT isfinite(freq_cutoff) OR freq_cutoff <= 0 OR freq_cutoff > 1)
        LIMIT 1
    """).fetchone()
    ref.require(not invalid, f"Incomplete frequency and homozygote count for {invalid}")
    return counts


def _replace_clinvar(db):
    # Keep the VCF anchor and the selected transcript, even for missing effects.
    db.execute("""
        CREATE OR REPLACE TABLE clinvar AS
        SELECT chr::VARCHAR AS chr, pos::BIGINT AS pos, id::BIGINT AS id,
               ref, alt, gene, ensg_id, effect, enst_id, nt_change, nt_pos::VARCHAR AS nt_pos,
               aa_change, aa_pos::VARCHAR AS aa_pos, is_pLOF::BIGINT AS is_pLOF,
               is_missense::BIGINT AS is_missense, is_indel::BIGINT AS is_indel,
               is_denovo::BIGINT AS is_denovo, is_intrans::BIGINT AS is_intrans,
               cls, star::BIGINT AS star
        FROM evidence ORDER BY chr, pos, ref, alt, ensg_id
    """)
    db.execute("COMMENT ON TABLE clinvar IS 'ClinVar per allele and ENSG. See manifest.json.'")


def _refresh_metrics(db):
    """Share current ClinVar summaries by ENSG. Keep constraints on their own ENST."""
    # The canonical ENST was used to annotate each ClinVar allele. Patient VEP
    # can pick a different transcript, so enumerate actual exon keys separately.
    db.execute("""
        CREATE TEMP TABLE exon_keys AS
        SELECT DISTINCT ensg_id, enst_id FROM exons
        SEMI JOIN gene_candidates USING (ensg_id)
        WHERE nullif(trim(enst_id), '') IS NOT NULL
    """)
    duplicate = db.execute("""
        SELECT ensg_id, enst_id FROM gene_metrics
        SEMI JOIN gene_candidates USING (ensg_id)
        WHERE nullif(trim(enst_id), '') IS NOT NULL
        GROUP BY ALL HAVING count(*) > 1 LIMIT 1
    """).fetchone()
    ref.require(not duplicate, f"Ambiguous parent gene metrics for {duplicate}")

    # Report genes separately from transcript rows. A gene with ten isoforms
    # still contributes just once to the number of available cutoffs.
    audit = _counts(db, """
        SELECT count(*) AS summary_genes, count(mocopav) AS frequency_genes,
               count(*) FILTER (freq_cutoff < 0.0000005) AS tiny_frequency_genes,
               count(lof_perc) AS lof_genes, count(mis_perc) AS missense_genes
        FROM gene_candidates
    """)
    audit.update(_counts(db, """
        SELECT count(*) AS parent_rows, count(g.ensg_id) AS matched_rows,
               count(*) FILTER (m.freq_cutoff > 0 AND g.freq_cutoff IS NULL) AS lost_frequency,
               count(*) FILTER (m.freq_cutoff > 0 AND g.freq_cutoff > 0
                                AND m.freq_cutoff <> g.freq_cutoff) AS changed_frequency,
               count(*) FILTER (m.lof_perc IS NOT NULL AND g.lof_perc IS NULL) AS lost_lof_fraction
        FROM gene_metrics m LEFT JOIN gene_candidates g USING (ensg_id)
    """))
    audit.update(_counts(db, """
        WITH selected AS (SELECT DISTINCT ensg_id, enst_id FROM clinvar)
        SELECT count(*) AS exon_pairs, count(s.enst_id) AS selected_exon_pairs,
               count(*) FILTER (s.enst_id IS NULL) AS alternate_exon_pairs,
               count(*) FILTER (m.enst_id IS NULL) AS added_rows
        FROM exon_keys e LEFT JOIN selected s USING (ensg_id, enst_id)
        LEFT JOIN gene_metrics m USING (ensg_id, enst_id)
    """))
    ref.require(audit["selected_exon_pairs"] > 0, "No selected ENSG/ENST pairs have parent exons")
    audit.update(_counts(db, """
        SELECT count(DISTINCT (ensg_id, enst_id)) AS missing_exon_keys,
               count(*) FILTER (cls IN ('P','LP')) AS plp_without_exons
        FROM clinvar ANTI JOIN exon_keys USING (ensg_id, enst_id)
    """))

    # Only create missing pairs attested by exons. No transcript constraint
    # is copied from another row, even if the transcript ID was reassigned.
    columns = {row[0] for row in db.execute("DESCRIBE gene_metrics").fetchall()}
    symbol = ", g.gene" if "gene" in columns else ""
    db.execute(f"""
        INSERT INTO gene_metrics BY NAME
        SELECT e.ensg_id, e.enst_id{symbol}
        FROM exon_keys e JOIN gene_candidates g USING (ensg_id)
        ANTI JOIN gene_metrics USING (ensg_id, enst_id)
        ORDER BY e.ensg_id, e.enst_id
    """)
    # Retain all parent keys, even those with no corresponding exon. Clear
    # obsolete measurements when the current release has no summary or value.
    db.execute("UPDATE gene_metrics SET " + ", ".join(f"{col} = NULL" for col in DERIVED))
    db.execute("UPDATE gene_metrics AS m SET " + ", ".join(f"{col} = g.{col}" for col in DERIVED)
               + " FROM gene_candidates g WHERE m.ensg_id = g.ensg_id")

    # Check every transcript against the independent step 03 summary, including
    # missing measurements, zero homozygotes and very small positive frequencies.
    mismatch = " OR ".join(f"m.{col} IS DISTINCT FROM g.{col}" for col in DERIVED)
    bad = db.execute(f"""
        SELECT m.ensg_id, m.enst_id FROM gene_metrics m LEFT JOIN gene_candidates g USING (ensg_id)
        WHERE {mismatch} LIMIT 1
    """).fetchone()
    ref.require(not bad, f"Stored ClinVar metrics mismatch for {bad}")
    missing = db.execute("""
        SELECT ensg_id, enst_id FROM exon_keys
        ANTI JOIN gene_metrics USING (ensg_id, enst_id) LIMIT 1
    """).fetchone()
    ref.require(not missing, f"Missing gene metrics for exon pair {missing}")
    db.execute("COMMENT ON TABLE gene_metrics IS 'Transcript constraints and ClinVar summaries by ENSG. See manifest.json.'")
    return audit


def _build(db_file, review, profile, threads):
    tables = profile["core"]["tables"]
    config = {"threads": threads, "temp_directory": str(db_file.parent / "spill")}
    with closing(duckdb.connect(str(db_file), config=config)) as db:
        counts = _check_inputs(db, db_file.parent, review)
        _replace_clinvar(db)
        metrics = _refresh_metrics(db)
        ref.require(metrics["parent_rows"] == tables["gene_metrics"]["rows"],
                    "Parent gene_metrics count differs from the manifest")
        db.execute("CHECKPOINT")
    # Reopen without any temporary inputs, exactly as the runtime will.
    with closing(duckdb.connect(str(db_file), read_only=True, config={"threads": threads})) as db:
        ref.require(not Repository(db).legacy_clinvar, "Expected gene-specific ClinVar matching")
        for name, expected in (("clinvar", counts["pairs"]),
                               ("gene_metrics", metrics["parent_rows"] + metrics["added_rows"])):
            rows = db.execute(f"SELECT count(*) FROM {name}").fetchone()[0]
            ref.require(rows == expected, f"Wrong row count after reopening {name}")
            columns = {k: t for k, t, *_ in db.execute(f"DESCRIBE {name}").fetchall()}
            tables[name].update(rows=rows, columns=columns)
        ref.require(tables["gene_metrics"]["columns"]["freq_cutoff"] == "DOUBLE",
                    "Expected a DOUBLE gene frequency cutoff")
    return counts, metrics


def stage(release, *, name, data=ref.ROOT / "data", store=ref.STORE, threads=4):
    """Build a named, inactive candidate. Return its immutable release ID."""
    ref.require(re.fullmatch("[0-9]{8}", release) and threads > 0,
                "Use a YYYYMMDD release and a positive thread count")
    ref.check_name(name)
    store = Path(store).expanduser().resolve()
    ref.require(not (store / name).exists() and not (store / name).is_symlink(),
                f"Release name already exists: {name}")
    ref.require(hasattr(Repository, "legacy_clinvar"), "Install the gene-specific classifier first")
    inputs = Path(data).expanduser().resolve() / "processed/clinvar" / release / "evidence"
    review_bytes = (inputs / "review.json").read_bytes()
    review = json.loads(review_bytes)
    ref.require(review["stage"] == "review" and review["release"] == release,
                "Expected step 03 review.json for this ClinVar release")
    version = review["parent"]["release_id"]
    ref.require(ref.SHA.fullmatch(version), "Step 03 must identify the parent by release ID")
    doc = ref.manifest(version, store=store)
    parent = ref.release_directory(version, store)
    core = parent / "core.duckdb"
    ref.require(not core.with_suffix(".duckdb.wal").exists(), "Unexpected WAL beside parent core")
    for file in ("core.duckdb", "gnomad.parquet"):
        ref.require(review["parent"]["sha256"][file] == doc["files"][file]["sha256"],
                    f"Step 03 used a different {file}")
    profile = doc["profile"]
    parquet = {key: parent / f"{key}.parquet" for key in ref.PARQUET}
    for key, path in parquet.items():
        profile["parquet"][key]["sha256"] = doc["files"][path.name]["sha256"]
    minimum = sum(meta["bytes"] for meta in doc["files"].values()) + core.stat().st_size
    ref.require(shutil.disk_usage(store).free > minimum,
                f"Allow at least {minimum / 1e9:.1f} GB plus working space in the store")
    print("Parent", version, flush=True)
    print("Verifying the step 03 outputs and copying the pinned core...", flush=True)
    with tempfile.TemporaryDirectory(dir=store, prefix=".clinvar-") as tmp:
        folder = Path(tmp)
        private = folder / "core.duckdb"
        _copy(core, private, doc["files"][core.name]["sha256"])
        for file in (EVIDENCE, GENES):
            _copy(inputs / file, folder / file, review["outputs_sha256"][file])
        print("Checking allele and gene evidence and rebuilding the two tables...", flush=True)
        counts, metrics = _build(private, review, profile, threads)
        meta = profile["core"]
        if "archive_sha256" in meta:
            meta["base_archive_sha256"] = meta.pop("archive_sha256")
        if "source" in meta:
            meta.setdefault("base_source", meta["source"])
        meta.update(source=f"Parent AAVC core with ClinVar {release} and refreshed gene metrics",
                    bytes=private.stat().st_size, sha256=ref.checksum(private))
        meta["tables"]["clinvar"].update(
            source=f"NCBI ClinVar GRCh38 {release}, AAVC allele and gene review",
            input_sha256=review["outputs_sha256"][EVIDENCE],
        )
        meta["tables"]["gene_metrics"].update(
            source="Parent transcript constraints with ClinVar-derived gene summaries shared by exact ENSG",
            input_sha256=review["outputs_sha256"][GENES],
        )
        profile.update(profile=name, parent_release=version)
        profile["clinvar_update"] = {
            "release": release, "duckdb": duckdb.__version__,
            "builder_sha256": ref.checksum(Path(__file__)),
            "review_sha256": hashlib.sha256(review_bytes).hexdigest(),
            "processed_sha256": review["processed_sha256"],
            "raw_vcf_sha256": review["raw_vcf_sha256"],
            "vep_sha256": review["vep"]["vep_sha256"],
            "submission_summary_sha256": review.get("submission_summary_sha256"),
            "biomart_sha256": review.get("biomart_sha256"),
            "intrans_source_release_id": review["parent"].get("intrans_source_release_id", version),
            "key": ["chr", "pos", "ref", "alt", "ensg_id"],
            "frequency": "Positive grpmax (fafmax_faf95_max), full stored precision",
            "nhomalt": "Homozygotes for the same winning allele",
            "inheritance": "Reported de novo and parent in-trans observations retained, including both",
            "metrics_policy": "Share the five ClinVar fields by exact ENSG across existing rows "
                              "and missing exon pairs for current genes. Keep transcript constraints "
                              "on their original rows. Unavailable measurements remain NULL.",
            "gene_level_fields": list(DERIVED),
            "inherited_fields": ["exons.highest_freq", "repeats.pat_vars"],
            "evidence": counts, "gene_metrics": metrics,
        }
        print(json.dumps(profile["clinvar_update"], indent=2), flush=True)
        if metrics["lost_frequency"] or metrics["lost_lof_fraction"]:
            print("Review prior rows with no current gene cutoff or LoF fraction. "
                  "See lost_frequency and lost_lof_fraction in the manifest.", flush=True)
        spec = folder / "profile.json"
        spec.write_text(json.dumps(profile, allow_nan=False), encoding="utf-8")
        return ref.stage(folder, profile_path=spec, overrides=parquet,
                         store=store, name=name, initial=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", help="ClinVar step 03 release date, YYYYMMDD")
    parser.add_argument("--name", required=True, help="Unused name for the inactive candidate")
    parser.add_argument("--data", type=Path, default=ref.ROOT / "data")
    parser.add_argument("--references", "--store", dest="store", type=Path, default=ref.STORE)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    try:
        version = stage(**vars(args))
    except (OSError, KeyError, ValueError, duckdb.Error, ref.ReferenceError) as exc:
        print(f"ClinVar staging failed: {exc}", file=sys.stderr)
        return 2
    print("Staged inactive candidate", args.name, version)
    print("CURRENT is unchanged. Validate the candidate before selection.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
