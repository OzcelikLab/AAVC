"""Build temporary ClinVar population annotations and gene metrics for review."""


def join_gnomad(db):
    """Match notebook 01 alleles to the pinned gnomAD view on all four VCF fields.

    Restrict the large Parquet scan by integer position before transforming strings.
    Keep VCF anchors unchanged. A matched record can have missing measurements.
    """
    db.execute("""
        CREATE OR REPLACE TEMP TABLE population AS
        WITH requested AS (
            SELECT DISTINCT variant_id, regexp_replace(upper(trim(chr)), '^CHR', '') AS contig,
                   pos, upper(ref) AS ref, upper(alt) AS alt
            FROM processed
        ), candidates AS (
            SELECT regexp_replace(upper(trim(CHROM)), '^CHR', '') AS contig,
                   POS, upper(REF) AS ref, upper(ALT) AS alt, maf, grpmax, nhomalt
            FROM gnomad SEMI JOIN (SELECT DISTINCT pos FROM requested) USING (pos)
        )
        SELECT DISTINCT p.variant_id, g.pos IS NOT NULL AS gnomad_matched,
               g.maf, g.grpmax, g.nhomalt
        FROM requested p LEFT JOIN candidates g
          ON p.pos = g.pos AND p.ref = g.ref AND p.alt = g.alt
         AND if(p.contig = 'M', 'MT', p.contig) = if(g.contig = 'M', 'MT', g.contig)
    """)

    # DISTINCT removed identical repeats. Never combine measurements from
    # different records, even if just one of them supplies a missing value.
    issue = db.execute("""
        SELECT variant_id, 'invalid frequency or homozygote count' FROM population
        WHERE maf NOT BETWEEN 0 AND 1 OR grpmax NOT BETWEEN 0 AND 1
           OR nhomalt < 0 OR try_cast(nhomalt AS BIGINT) IS DISTINCT FROM nhomalt
        UNION ALL
        SELECT variant_id, 'conflicting records' FROM population
        GROUP BY variant_id HAVING count(*) > 1
        LIMIT 1
    """).fetchone()
    if issue:
        db.execute("DROP TABLE temp.population")
        raise ValueError(f"gnomAD {issue[1]} for {issue[0]}")


def gene_summary(db):
    """Summarize distinct alleles per ENSG from the gene-specific evidence table.

    An unknown consequence can change a fraction, so withhold that fraction.
    AAVC selects the MoCoPaV using the largest positive grpmax among P/LP alleles
    with at least two gene-specific stars. Break equal frequencies by variant ID.
    Keep the selected allele's raw frequency and homozygote count together.
    """
    db.execute("""
        CREATE OR REPLACE TEMP TABLE gene_candidates AS
        WITH alleles AS (
            SELECT DISTINCT ensg_id, gene, variant_id, cls, star, is_pLOF, is_missense,
                   gnomad_matched, grpmax, nhomalt,
                   cls IN ('P', 'LP') AS plp,
                   plp AND star >= 2 AS eligible,
                   eligible AND gnomad_matched AND grpmax > 0 AS positive
            FROM evidence
        ), counts AS (
            SELECT ensg_id,
                   CASE WHEN count(DISTINCT gene) > 1
                        THEN error('Multiple gene symbols for ' || ensg_id)
                        ELSE min(gene) END AS gene,
                   CASE WHEN count(DISTINCT variant_id) <> count(*)
                        THEN error('Conflicting allele evidence for ' || ensg_id)
                        ELSE count(*) END AS n_variants,
                   count(*) FILTER (WHERE plp) AS n_plp,
                   count(*) FILTER (WHERE plp AND is_pLOF = 1) AS n_plp_plof,
                   count(*) FILTER (WHERE plp AND is_pLOF IS NULL) AS n_plp_plof_unknown,
                   count(*) FILTER (WHERE is_missense = 1) AS n_missense,
                   count(*) FILTER (WHERE plp AND is_missense = 1) AS n_plp_missense,
                   count(*) FILTER (WHERE is_missense IS NULL) AS n_missense_unknown,
                   count(*) FILTER (WHERE eligible) AS n_plp_2star,
                   count(*) FILTER (WHERE eligible AND NOT gnomad_matched)
                       AS n_plp_2star_unmatched,
                   count(*) FILTER (WHERE eligible AND grpmax IS NULL)
                       AS n_plp_2star_missing_grpmax,
                   count(*) FILTER (WHERE eligible AND nhomalt IS NULL)
                       AS n_plp_2star_missing_nhomalt,
                   count(*) FILTER (WHERE positive) AS n_plp_2star_positive
            FROM alleles GROUP BY ensg_id
        ), winners AS (
            SELECT ensg_id, variant_id AS mocopav, grpmax AS freq_cutoff, nhomalt,
                   count(*) OVER (PARTITION BY ensg_id, grpmax) AS n_mocopav_ties
            FROM alleles WHERE positive
            QUALIFY row_number() OVER (
                PARTITION BY ensg_id ORDER BY grpmax DESC, variant_id
            ) = 1
        )
        SELECT c.*,
               CASE WHEN n_plp >= 10 AND n_plp_plof_unknown = 0
                    THEN n_plp_plof / n_plp END AS lof_perc,
               CASE WHEN n_missense > 0 AND n_missense_unknown = 0
                    THEN n_plp_missense / n_missense END AS mis_perc,
               coalesce(w.n_mocopav_ties, 0) AS n_mocopav_ties,
               w.mocopav, w.freq_cutoff, w.nhomalt
        FROM counts c LEFT JOIN winners w USING (ensg_id)
    """)
