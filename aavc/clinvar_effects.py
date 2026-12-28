"""Check an existing ClinVar VEP run and prepare transcript effects in memory."""

from . import references, run_clinvar_vep
from .variants import normalize_chromosome, open_variant_input


def _check_alleles(db, vcf):
    """Compare all VCF alleles, including records with no transcript consequence."""
    db.execute("CREATE TEMP TABLE _vcf_keys (variant_id VARCHAR)")
    records = 0
    batch = []
    try:
        with open_variant_input(vcf) as handle:
            header, _ = run_clinvar_vep._header(handle)
            for number, line in enumerate(handle, header + 1):
                if line.isspace():
                    continue
                # Leave the potentially large INFO field intact. Only load_effects
                # needs to parse it, and only when the compact file cannot be reused.
                fields = line.split("\t", 7)
                if len(fields) < 8 or not fields[1].isdecimal():
                    raise ValueError(f"Malformed VCF record on line {number}")
                chrom, pos, _, ref, alts = fields[:5]
                key = f"{normalize_chromosome(chrom)}-{int(pos)}-{ref.upper()}-"
                batch.extend(key + alt for alt in alts.upper().split(","))
                records += 1
                if len(batch) >= 50_000:
                    db.execute("INSERT INTO _vcf_keys SELECT unnest(?)", [batch])
                    batch.clear()
        if batch:
            db.execute("INSERT INTO _vcf_keys SELECT unnest(?)", [batch])
        alleles, missing, extra = db.execute("""
            SELECT count(v.variant_id), countif(v.variant_id IS NULL),
                   countif(p.variant_id IS NULL)
            FROM (SELECT DISTINCT variant_id FROM processed) p
            FULL JOIN (SELECT DISTINCT variant_id FROM _vcf_keys) v USING (variant_id)
        """).fetchone()
        if missing or extra:
            raise ValueError(f"VEP VCF allele mismatch: {missing} missing, {extra} extra")
        return records, alleles
    finally:
        db.execute("DROP TABLE temp._vcf_keys")


def _compact_input(db, compact, vep_sha256):
    if compact is None or not compact.exists():
        return None
    hashes = db.execute("""
        SELECT DISTINCT processed_sha256, vep_sha256 FROM read_parquet(?) LIMIT 2
    """, [str(compact)]).fetchall()
    if len(hashes) != 1 or not hashes[0][0]:
        raise ValueError("Expected one consistent pair of source hashes in VEP compact file")
    processed_hash, vcf_hash = hashes[0]
    if vcf_hash != vep_sha256:
        raise ValueError("VEP compact file was produced from a different VCF")
    return processed_hash


def _load_compact(db, compact):
    db.execute("""
        CREATE TEMP TABLE effects AS
        SELECT variant_id, ensg, enst, effect, nt_change, nt_pos, aa_change, aa_pos,
               is_pLOF, is_missense
        FROM read_parquet(?)
    """, [str(compact)])
    issue = db.execute("""
        SELECT 'duplicate key', variant_id, ensg, enst FROM effects
        GROUP BY variant_id, ensg, enst HAVING count(*) > 1
        UNION ALL
        SELECT 'unexpected key', variant_id, ensg, enst FROM effects
        ANTI JOIN processed USING (variant_id, ensg, enst)
        UNION ALL
        SELECT 'invalid consequence', variant_id, ensg, enst FROM effects
        WHERE coalesce(effect, '') IN ('', '.')
           OR coalesce(is_missense, -1) NOT IN (0, 1)
           OR coalesce(is_pLOF, -1) NOT IN (0, 1)
        LIMIT 1
    """).fetchone()
    if issue:
        raise ValueError(f"VEP compact file contains {issue[0]} for {issue[1:]}")
    counts = db.execute("""
        SELECT (SELECT count(*) FROM processed) AS processed_pairs,
               count(*) AS matched_pairs, countif(is_missense = 1) AS missense_pairs,
               countif(is_missense = 1 AND
                       (nt_change IS NULL OR aa_change IS NULL OR aa_pos IS NULL))
                   AS missense_missing_hgvs,
               countif(is_pLOF = 1) AS plof_pairs
        FROM effects
    """)
    report = dict(zip((c[0] for c in counts.description), counts.fetchone(), strict=True))
    report["unmatched_pairs"] = report["processed_pairs"] - report["matched_pairs"]
    # The compact format does not preserve duplicate CSQ counts.
    report["duplicate_annotations"] = None
    return report


def prepare_effects(db, vcf, compact, processed_sha256):
    """Create temporary effects for validated notebook 01 rows in processed.

    A change to any notebook column changes the Parquet hash. Re-extract exact
    allele, ENSG and ENST matches from the original VCF in that case. Never run
    VEP or replace either input. Unmatched pairs remain absent for a left join.
    """
    db.execute("DROP TABLE IF EXISTS temp.effects")
    vep_sha256 = references.checksum(vcf)
    previous = _compact_input(db, compact, vep_sha256)
    records, alleles = _check_alleles(db, vcf)
    try:
        if previous is not None and previous == processed_sha256:
            status = "current"
            report = _load_compact(db, compact)
        else:
            status = "missing" if previous is None else "processed_changed"
            report = run_clinvar_vep.load_effects(db, vcf)
        if not report["matched_pairs"]:
            raise ValueError("No matching VEP transcript annotations")
    except Exception:
        db.execute("DROP TABLE IF EXISTS temp.effects")
        raise
    return {
        **report,
        "source": "compact" if status == "current" else "vcf",
        "compact_status": status,
        "processed_sha256": processed_sha256,
        "compact_sha256": references.checksum(compact) if previous else None,
        "compact_processed_sha256": previous,
        "vep_sha256": vep_sha256,
        "vcf_records": records,
        "vcf_alleles": alleles,
    }
