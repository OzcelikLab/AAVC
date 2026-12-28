"""Build reviewable ClinVar inheritance flags. Neither flag certifies PS2 or PM3."""

import duckdb


def parent_has_ensg(db: duckdb.DuckDBPyConnection) -> bool:
    """The attached parent may predate the addition of ensg_id to clinvar."""
    columns = db.execute("DESCRIBE legacy.clinvar").fetchall()
    return any(name.lower() == "ensg_id" for name, *_ in columns)


def build_inheritance(db: duckdb.DuckDBPyConnection) -> None:
    """Read notebook 01's processed pairs, raw_overlap and the attached parent core.

    raw_overlap contains Variation IDs with multiple raw GENEINFO entries, including
    sites where only one gene mapped. Both output tables live in this connection.
    A NULL flag means no assignment was made, including when evidence is missing.
    """
    if parent_has_ensg(db):
        # An invalid gene key must never switch this record to symbol matching.
        problem = db.execute("""
            SELECT chr, pos, ref, alt, ensg_id FROM legacy.clinvar
            GROUP BY ALL
            HAVING count(*) > 1 OR coalesce(pos, 0) < 1 OR ref = alt
                OR NOT regexp_full_match(coalesce(chr, ''), '[1-9]|1[0-9]|2[0-2]|X|Y|MT')
                OR NOT regexp_full_match(coalesce(ref, ''), '[ACGT]+')
                OR NOT regexp_full_match(coalesce(alt, ''), '[ACGT]+')
                OR NOT regexp_full_match(coalesce(ensg_id, ''), 'ENSG[0-9]+(_PAR_Y)?')
            LIMIT 1
        """).fetchone()
        if problem:
            raise ValueError(f"Invalid or duplicate parent ClinVar allele–gene key {problem}")
        rows = _GENE_ROWS
    else:
        rows = _LEGACY_ROWS
    db.execute(_TRANS_AUDIT.format(rows=rows))
    db.execute(_INHERITANCE)


# Keep each positive pair separate, even when another gene at the same allele
# carries a different flag. A new symbol or transcript does not change the ENSG.
_GENE_ROWS = """
    SELECT chr, pos, ref, alt, 1::BIGINT AS legacy_rows,
           gene AS legacy_gene, enst_id AS legacy_enst, cls AS legacy_class,
           false AS discordant, 'parent_ensg' AS gene_resolution, ensg_id AS ensg
    FROM legacy.clinvar WHERE is_intrans = 1
"""


# Compare all rows at each positive allele, including any negative or missing
# flags. Preserve unmatched and ambiguous legacy records in the audit.
_LEGACY_ROWS = r"""
WITH positive_keys AS (
    SELECT (chr, pos, ref, alt) AS allele FROM legacy.clinvar WHERE is_intrans = 1
), old AS (
    SELECT chr, pos, ref, alt, count(*) AS legacy_rows,
           string_agg(DISTINCT trim(gene), '|' ORDER BY trim(gene)) AS legacy_gene,
           string_agg(DISTINCT trim(enst_id), '|' ORDER BY trim(enst_id)) AS legacy_enst,
           string_agg(DISTINCT cls, '|' ORDER BY cls) AS legacy_class,
           count(DISTINCT (trim(gene), trim(enst_id), cls, is_intrans)) > 1 AS discordant
    FROM legacy.clinvar
    WHERE (chr, pos, ref, alt) IN (SELECT allele FROM positive_keys)
    GROUP BY chr, pos, ref, alt
), exons AS (
    SELECT DISTINCT chr, gene, ensg_id AS ensg,
           regexp_extract(enst_id, '^(ENST[0-9]+)(\.[0-9]+)?$', 1) AS enst
    FROM legacy.exons
), symbols AS (
    -- The exact symbol on this chromosome must not identify competing genes.
    SELECT chr, gene, min(ensg) AS symbol_ensg, count(DISTINCT ensg) AS n_ids,
           bool_or(in_parent) AS parent_symbol
    FROM (SELECT chr, gene, ensg, true AS in_parent FROM exons
          UNION ALL SELECT chr, gene, ensg, false FROM processed)
    GROUP BY chr, gene
), tokens AS (
    SELECT DISTINCT chr, legacy_enst,
           unnest(regexp_split_to_array(legacy_enst, '[,;|&\s]+')) AS token
    FROM old WHERE legacy_enst NOT IN ('', '.', '-')
), transcripts AS (
    -- Multiple transcript tokens are usable only when all resolve to one ENSG.
    SELECT t.chr, legacy_enst, min(e.ensg) AS transcript_ensg,
           count(DISTINCT e.ensg) <> 1 OR bool_or(e.ensg IS NULL) AS unresolved
    FROM tokens t LEFT JOIN exons e
      ON t.chr = e.chr AND regexp_full_match(token, 'ENST[0-9]+(\.[0-9]+)?')
     AND split_part(token, '.', 1) = e.enst
    GROUP BY t.chr, legacy_enst
)
SELECT o.*,
       CASE WHEN NOT regexp_full_match(coalesce(legacy_gene,''), '[A-Za-z0-9][A-Za-z0-9_.-]*')
                 THEN 'no_single_symbol'
            WHEN n_ids > 1 THEN 'ambiguous_symbol'
            WHEN unresolved THEN 'unresolved_transcript'
            WHEN symbol_ensg <> transcript_ensg THEN 'symbol_transcript_disagree'
            WHEN transcript_ensg IS NOT NULL THEN 'transcript'
            WHEN symbol_ensg IS NULL THEN 'unknown_symbol'
            WHEN parent_symbol THEN 'parent_symbol'
            ELSE 'current_symbol' END AS gene_resolution,
       CASE WHEN gene_resolution IN ('transcript', 'parent_symbol', 'current_symbol')
            THEN coalesce(transcript_ensg, symbol_ensg) END AS ensg
FROM old o LEFT JOIN symbols s ON o.chr = s.chr AND o.legacy_gene = s.gene
LEFT JOIN transcripts t ON o.chr = t.chr AND o.legacy_enst = t.legacy_enst
"""


# Include other genes in the count to distinguish an absent allele from a lost
# gene assignment. Only an exact allele and ENSG match supplies current_label.
_TRANS_AUDIT = """
CREATE OR REPLACE TEMP TABLE legacy_trans_audit AS
WITH resolved AS (
    {rows}
), matched AS (
    SELECT r.*, count(p.ensg) AS current_genes,
           max(p.label) FILTER (WHERE p.ensg = r.ensg) AS current_label
    FROM resolved r LEFT JOIN processed p USING (chr, pos, ref, alt)
    GROUP BY ALL
)
SELECT chr, pos, ref, alt, legacy_gene, legacy_enst, legacy_class, legacy_rows,
       ensg, gene_resolution, concat_ws('-', chr, pos, ref, alt) AS variant_id, current_label,
       CASE WHEN discordant THEN 'conflicting_legacy_rows'
            WHEN legacy_class IS NULL OR legacy_class NOT IN ('P', 'LP') THEN 'legacy_not_plp'
            WHEN current_genes = 0 THEN 'absent_allele'
            WHEN ensg IS NULL THEN 'unresolved_gene'
            WHEN current_label IS NULL THEN 'different_gene'
            WHEN current_label NOT IN ('P', 'LP') THEN 'current_not_plp'
            ELSE 'legacy_positive' END AS intrans_status
FROM matched
"""


# VCF ORIGIN is a bit mask for the allele. An overlapping locus also needs a
# matching report in the gene's qualifying submissions. "na" records the origin
# with no numeric count. Counts across SCVs may refer to the same individuals.
_INHERITANCE = r"""
CREATE OR REPLACE TEMP TABLE inheritance AS
WITH reports AS (
    SELECT p.variant_id, p.ensg, p.label,
           coalesce(a.intrans_status, 'no_matched_legacy_positive') AS intrans_status,
           p.n_genes > 1 OR p.variation_id IN (SELECT variation_id FROM raw_overlap) AS overlap,
           CASE WHEN regexp_full_match(trim(p.ORIGIN), '[0-9]+')
                THEN try_cast(p.ORIGIN AS BIGINT) & 32 END AS origin_bit,
           list_bool_or(list_transform(p.origin_counts, lambda s:
               trim(s.scv) NOT IN ('', '.', '-') AND regexp_matches(s.counts,
                  '(^|[,;|])\s*de\s+novo\s*:\s*([1-9][0-9]*|na)\s*($|[,;|])', 'i')
           )) AS gene_report
    FROM processed p LEFT JOIN legacy_trans_audit a USING (chr, pos, ref, alt, ensg)
), decisions AS (
    SELECT variant_id, ensg, intrans_status,
           CASE WHEN label IS NULL OR label NOT IN ('P', 'LP') THEN 'current_not_plp'
                WHEN origin_bit = 32 AND gene_report THEN 'vcf_and_gene_scv'
                WHEN gene_report THEN 'scv_without_vcf_bit'
                WHEN origin_bit IS NULL THEN 'missing_or_invalid_origin'
                WHEN origin_bit = 0 THEN 'no_denovo_report'
                WHEN overlap THEN 'overlap_without_gene_scv'
                ELSE 'vcf_single_gene' END AS denovo_status
    FROM reports
)
SELECT variant_id, ensg,
       CASE WHEN intrans_status = 'legacy_positive' THEN 1::BIGINT END AS is_intrans,
       intrans_status,
       CASE WHEN denovo_status IN ('vcf_and_gene_scv', 'vcf_single_gene')
            THEN 1::BIGINT END AS is_denovo,
       denovo_status
FROM decisions
"""
