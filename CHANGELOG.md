# AAVC v2

## 2.0.1 · Canonical splice sites

AAVC no longer assigns PP3 from a high Pangolin score for single-nucleotide variants at donor +1/+2 or acceptor −1/−2 positions. Independent missense evidence can still support PP3.

We reran the v2 benchmarks and updated the [saved classifications](https://doi.org/10.5281/zenodo.25747758), tables, figures and runtimes.

## What’s new in v2

- **Automatic input preparation.** Supply GRCh38 variant IDs (`CHROM-POS-REF-ALT`) or a raw VCF. AAVC runs Ensembl VEP offline and retrieves scores and population frequencies locally. It also accepts VEP-annotated VCFs and prepared TSVs.
- **Overlapping genes.** AAVC selects a transcript and reports a separate classification for each eligible allele–gene pair.
- **Reports for clinical review.** Genotyped VCFs produce an Excel or TSV report with one row per carrier, allele and gene. It includes sample ID, genotype, zygosity, quality measures, classification and supporting criteria. At multiallelic sites, the report identifies which alternate alleles each sample carries.
- **Updated predictors.** FuncVEP replaces REVEL and BayesDel for missense predictions. CTE is the default, with CTI and SP also available. Gene-specific [Pangolin scores](https://doi.org/10.5281/zenodo.15649338) replace SpliceAI for GRCh38 single-nucleotide variants. These precomputed scores are redistributable under CC BY 4.0.
- **Updated ClinVar reference.** This release uses the 15 December 2026 snapshot. See [Updating ClinVar](CLINVAR_UPDATE.md) to incorporate later releases.
- **Portable setup.** A versioned DuckDB and Parquet reference bundle replaces the PostgreSQL server. Each run records software versions, reference ID, settings and file checksums.
- **Parallel processing.** AAVC batches database lookups, indexes genomic intervals and distributes scoring across workers.
- **Reusable evidence.** A local cache lets AAVC skip VEP and evidence lookups for previously annotated alleles when the reference and settings are compatible. AAVC reapplies the selected FuncVEP model and scoring settings each time.

## Classification fixes

- **Gene-specific evidence.** ClinVar classifications and inheritance observations now require a matching allele and Ensembl gene ID. Missense PS1 and PM5 comparisons also require the same transcript and exclude the query allele.
- **Splice PS1.** AAVC now compares variants only within the same donor or acceptor region of the same gene and transcript. It excludes the query allele and counts each other ClinVar allele once. If both missense and splice evidence support PS1, only the strongest assignment counts.
- **Protein domains and intervals.** The truncation check now examines all matching domain intervals. Previously, it could stop after the first. Domain searches respect chromosome and strand. ClinVar range searches now cover the full interval.
- **PVS1 and PM4.** AAVC evaluates coding and splice effects separately. SpliceVault results can no longer erase stronger coding evidence for nonsense-mediated decay or loss of a stop codon. The strongest PVS1 counts once and prevents double-counting the length change under PM4.
- **Missing protein-loss estimates.** When a splice rule requires a loss fraction and the value is missing or invalid, AAVC preserves an independently supported coding PVS1 or reports an annotation error.
- **Splice scores.** AAVC retains low Pangolin scores, including zero. For eligible predictions, the default cutoffs are ≤0.05 for BP4 and ≥0.15 for PP3. Intermediate and missing scores contribute no splice prediction points.
- **Mixed missense and splice effects.** AAVC evaluates both predictions independently. The strongest PP3 takes priority. BP4 requires both predictions to support a benign effect and uses the weaker strength. Only one prediction criterion counts.
- **BP7.** Low phyloP alone no longer qualifies. Synonymous and intronic single-nucleotide variants must pass exon-boundary checks, have a measured low Pangolin score and qualify for BP4. A matching SpliceVault record, PS1, PP3 or evidence of protein loss blocks BP7.

## Benchmark results

We compared the public v1 implementation (REVEL) with v2.0.1 (FuncVEP-CTE). Strict concordance rose from **75.51% to 86.32%** on [ClinGen](notebooks/05_benchmark_clingen.ipynb) and from **38.34% to 85.91%** on [labeled ClinVar pairs](notebooks/06_benchmark_clinvar.ipynb). Most of the ClinVar gain came from additional benign or likely benign calls that agreed with the reference.

Strict concordance counts pathogenic or likely pathogenic (P/LP) and benign or likely benign (B/LB) calls that agree with the reference direction. All shared allele–gene pairs stay in the denominator, including uncertain calls. The benchmarks disabled PP5, BP6 and PM2.

Among definitive v2 CTE calls on these shared pairs, **99.61% agreed with ClinGen and 99.73% agreed with ClinVar**. Of the 987,458 labeled ClinVar pairs that v1 classified as uncertain, v2 CTE made definitive calls for **80.35%**. Of these, **99.81%** agreed with ClinVar.

See the [benchmark results](README.md#benchmark-results) for both FuncVEP models and expanded concordance.

### Changes in ACMG criteria

Of the pairs scored by v1, CTE and CTI, [1,606,385 had P/LP or B/LB labels](results/benchmarks/clinvar/20261215/tables/criteria_changes.tsv) and [2,263,835 were ClinVar VUS](results/benchmarks/clinvar/20261215/tables/vus/criteria_changes.tsv). The table shows how often v2 CTE added or dropped a criterion relative to v1. The counts reflect changes to rules, predictors and reference data together.

| Criterion | Gained on labeled pairs | Lost on labeled pairs | Gained on VUS pairs | Lost on VUS pairs |
|---|---:|---:|---:|---:|
| PS1 | 7,075 | 16,708 | 12,778 | 6,088 |
| PVS1 | 2,402 | 258 | 3,811 | 317 |
| PM1 | 10,222 | 2,331 | 56,986 | 44,111 |
| PM4 | 405 | 39 | 476 | 95 |
| BP7 | 815,358 | 5,309 | 11,223 | 4,293 |
| BP4 | 922,111 | 20,427 | 278,497 | 238,807 |
| PP3 | 15,540 | 52,333 | 196,992 | 101,625 |

The table excludes changes in strength. Both versions assigned PS1 but differed in strength on 16,815 labeled pairs and 1,141 VUS pairs. PS1 totals include both missense and splice evidence.

### End-to-end runtime

We timed each configuration once, including input preparation, classification and output.

- **[ClinGen](results/benchmarks/clingen/202410/tables/speedup.tsv) (5,421 alleles).** With caching disabled, v2 CTE took 35 seconds with 72 workers, compared with 37 minutes 39 seconds for serial v1 (**64.49× faster**). With one worker each, v2 CTE was **11.78× faster**.
- **[ClinVar](results/benchmarks/clinvar/20261215/tables/speedup.tsv) (1,718,906 alleles).** Both pipelines requested 72 workers. We used an external wrapper to parallelize v1. Relative to v1, v2 CTE was **10.36× faster** with caching disabled and **22.82× faster** with a populated cache. The latter comparison excludes the initial cache build.

## Known limitations and next steps

- **SpliceVault.** The source lacks gene and transcript IDs. There are 27,199 reported duplicate records with conflicting values. AAVC reports conflicts and uses the first match for scoring. Next steps include resolving these conflicts and evaluating Pangolin 10k for splice prediction.
- **Inheritance evidence (PM3).** AAVC carries forward qualifying *in trans* observations from 2024 when the same allele–gene pair remains pathogenic or likely pathogenic. Newer submissions still need systematic review for phase.
- **Splice evidence.** The Pangolin thresholds need independent validation. For splice PS1, review the comparator’s eligibility, the predicted RNA effects and the evidence strength.
