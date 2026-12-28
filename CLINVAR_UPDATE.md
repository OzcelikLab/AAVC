# Updating ClinVar in AAVC

Start with an installed GRCh38 reference such as `GRCh38-v2`. This **parent** supplies the core database, exon mappings, existing in-trans observations and four annotation files, including gnomAD. The workflow builds a separate release with an updated `clinvar` table and five refreshed fields in `gene_metrics`. The active reference stays unchanged until step 06.

**For classification with an installed reference, you can skip this guide.** The source downloads and step 03 evidence are build inputs. AAVC can run from the installed reference without the `data/` directory.

## Before you start

1. Set up [AAVC](README.md) and [install the reference](DATABASE.md). The code repository does not include the reference or source downloads. Allow space for another complete release, a temporary copy of the core database, VEP results and DuckDB working files.
2. Install offline Ensembl VEP with its matching human GRCh38 cache and FASTA. Use a compatible Ensembl release for the BioMart export below. This workflow reuses the parent’s gnomAD data.
3. Run shell commands in Bash from the project root. For the notebooks, use the same Python environment and a fresh kernel. If needed, install JupyterLab with `python -m pip install jupyterlab` and launch `python -m jupyterlab` from the project root in a second terminal.

The examples use the default `references/` folder. For a [separate reference store](DATABASE.md#use-a-reference-on-another-drive), append `--references "$refs"` to the AAVC reference commands, both classification runs and the Python commands in steps 03 and 05. Use `parent=$(cat "$refs/CURRENT")` and read the new manifest under `"$refs/$name/"`. The notebooks and the VEP command use the project data paths.

Set `release` to the ClinVar snapshot date in YYYYMMDD format. The example uses `20261215`. Choose an unused name for the new reference. Use the same shell for all commands and save the full parent ID for comparison and rollback.

```bash
release=20261215
name="GRCh38-v2-clinvar-${release}"
python -m aavc list
parent=$(cat references/CURRENT)
python -m aavc verify "$parent"
mkdir -p "data/raw/clinvar/$release" data/raw/biomart
```

Confirm that the active release is the intended parent and that verification succeeds. Keep the parent installed. Record the code revision, parent ID, download URLs and dates, Ensembl release, VEP version, cache and FASTA with your build notes.

### Source files

Download the [ClinVar GRCh38 VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/) and [submission summary](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/) from the **same NCBI release**. Check the snapshot dates on rolling downloads and verify published checksums where available. Keep both files compressed and use the local names below with your date.

```text
data/raw/clinvar/20261215/clinvar_20261215.vcf.gz
data/raw/clinvar/20261215/submission_summary_20261215.txt.gz
data/raw/biomart/mart_export_ensembl_canonical_22_dec_2026.txt
```

Use the full files. Notebook 01 reads the VCF identifiers and INFO fields, including `GENEINFO`, `CLNSIG`, `CLNREVSTAT` and `ORIGIN`. It needs the submission columns `VariationID`, `SCV`, `SubmittedGeneSymbol`, `ClinicalSignificance`, `ReviewStatus`, `Submitter`, `Description`, `OriginCounts` and `ContributesToAggregateClassification`.

For the third file, use the human genes dataset in [Ensembl BioMart](https://www.ensembl.org/biomart/martview). Filter to Ensembl canonical transcripts. Export tab-separated text with these headers and unversioned stable IDs. Reuse the export if the gene and transcript mapping stays fixed.

```text
Gene name	Chromosome/scaffold name	Gene stable ID	Transcript stable ID	Gene type	Transcript type
```

## 01. Prepare allele–gene pairs

Open [01_prepare_clinvar.ipynb](notebooks/01_prepare_clinvar.ipynb). In the first code cell set `release` to the same date as in Bash and `biomart` to the export path. Run the cells in order. At **Review before export**, check the assignment counts, panel corrections, fallbacks and genes with different labels for the same allele.

The notebook filters to eligible germline alleles with at least one ClinVar star. It matches each symbol to one Ensembl gene (ENSG) on the same chromosome and assigns a class (`label`) and review level (`stars`) to each retained pair. AAVC uses P, LP, B and LB. A mixture of definite and likely submissions gives LP or LB within the agreed direction. The notebook keeps the original ClinVar fields, `binary_label`, supporting submissions’ origin counts and the reason for any VCF classification fallback.

**Leave the dates in the exception rules intact.** The reviewed panel corrections and *CFTR* practice guideline exception apply only to `20261215`. Other releases require a matching submitted gene for guidelines. Check dropped panels and guidelines in `review_queue` before adding any new release-specific rule. Document the supporting submission accession, version and rationale.

Export writes three files under `data/processed/clinvar/$release/`. Repeating the export replaces that date’s files.

| File | Contents |
| --- | --- |
| `clinvar_processed.parquet` | One row per retained allele and ENSG, including the selected transcript (ENST) |
| `clinvar_variants.txt` | One distinct genomic allele ID per line |
| `clinvar_inputs.json` | Snapshot date and SHA-256 hashes of both downloads, the BioMart export and the processed Parquet |

## 02. Annotate all transcripts with VEP

Run VEP once for each distinct allele set and VEP configuration. The ClinVar command preserves all transcript annotations so step 03 can select the ENST from notebook 01. A patient VEP run can omit that transcript. Adjust `--vep-forks` to fit available memory. If needed, specify `--vep-path`, `--vep-cache-dir` (default `~/.vep`) and `--fasta`.

```bash
python -m aavc.run_clinvar_vep \
  "data/processed/clinvar/$release/clinvar_processed.parquet" \
  "data/annotations/clinvar/$release/clinvar.vep.vcf.gz" \
  --vep-forks 8 \
  --compact "data/annotations/clinvar/$release/clinvar_effects.parquet"
```

Keep the VEP VCF. The compact Parquet speeds up step 03. The command refuses to overwrite either output.

**If VEP has already run**, skip this command when the same alleles, resources and settings were used. Step 03 checks the full allele set, including records without consequences. It reads effects from the VCF if the compact file is absent or the processed Parquet has changed. If the compact file came from another VCF, move it aside. To regenerate only the compact file, add `--reuse-vcf` to the command above. For a changed allele set or VEP configuration, archive both old files before rerunning VEP at the expected paths.

## 03. Prepare evidence

```bash
python -m aavc.prepare_clinvar_evidence "$release" --parent "$parent" --threads 8
```

This command reads the selected parent, verifies the core and gnomAD hashes, and reconciles retained pairs with the raw VCF. It checks the raw VCF and processed Parquet against `clinvar_inputs.json` when present and copies the recorded submission and BioMart hashes into the report.

Run one build per date at a time. Repeating step 03 replaces the following files in `data/processed/clinvar/$release/evidence/`. **Keep them together through review and staging.**

| File | Contents |
| --- | --- |
| `clinvar_evidence.parquet` | Class, stars, transcript, consequences, population measurements and inheritance evidence per allele and ENSG |
| `gene_candidates.parquet` | Gene summaries, denominators, frequency ties and missing measurements |
| `legacy_trans_audit.parquet` | Transfer decision for each positive parent allele or allele–gene pair |
| `review.json` | Parent ID, file hashes, coverage, counts and review notes |

### Evidence rules

- **VEP** matches chromosome, position, REF, ALT, ENSG and ENST. Missing effects leave consequence flags null. A predicted loss-of-function consequence alone does not establish PVS1.
- **De novo** (`is_denovo`) requires P/LP and bit 32 in the current VCF `ORIGIN` mask. If raw `GENEINFO` lists multiple genes or several genes mapped, the same gene also needs a qualifying submission with a positive de novo count or `de novo:na` (origin reported without a count). Separate submissions may refer to the same person.
- **In trans** (`is_intrans`) carries forward a positive parent flag only when the same allele and ENSG are P/LP in both snapshots. For a parent without ENSG identifiers, AAVC resolves one gene using the chromosome, symbol and available transcript mappings. Ambiguous or conflicting assignments remain unassigned. The original observations date to 2024. The workflow neither searches new submissions for phase nor recovers flags absent from the immediate parent.
- **gnomAD** matches chromosome, position, REF and ALT with the original VCF anchors. Unmatched alleles, missing measurements and measured zeros are distinct. Conflicting records stop the build. The reference uses `grpmax` as `fafmax_faf95_max` and `nhomalt` as the homozygote count. Confirm these definitions if the population source changes.

A null inheritance flag means unassigned. AAVC can score **both PS2 and PM3** when both flags are present. The observations alone cannot confirm parentage, phase or disease relevance.

### Gene metrics

The [calculation](aavc/clinvar_population.py) counts each allele once per ENSG.

| Fields | Calculation |
| --- | --- |
| `lof_perc` | Fraction of P/LP alleles with predicted loss of function. Requires at least ten P/LP alleles and complete loss-of-function flags for that set. |
| `mis_perc` | P/LP missense alleles divided by all retained missense alleles. Requires complete missense flags and a nonzero denominator. |
| `mocopav`, `freq_cutoff`, `nhomalt` | Among P/LP alleles with at least two AAVC stars, choose the highest positive observed `grpmax`. Break ties by the first variant ID in lexical order. Store the selected allele, its full available frequency precision and its own homozygote count. |

Missing population measurements may lower the observed maximum. At scoring time AAVC rounds the frequency upward for BS1 and adds two to the homozygote count for BS2. Without a gene cutoff, the defaults are 0.015 and two homozygotes. The gene cutoff also affects the rarity check for PM2, whose score is off by default. A loss-of-function fraction above 0.85 supports BP1 for missense variants.

## 04. Review the evidence

Set `release` in [04_review_clinvar.ipynb](notebooks/04_review_clinvar.ipynb). Run the cells in order. The notebook verifies the processed Parquet and three evidence Parquets against `review.json` and leaves them unchanged.

1. Reconcile the pair count with step 01. Check class and star distributions, missing VEP effects, incomplete missense annotations and unmatched exon keys.
2. Reconcile transferred flags with the parent audit. Check unresolved genes, de novo assignments at overlapping loci and the count with both flags.
3. Check gnomAD coverage, missing values, ties and changes to gene cutoffs. Investigate unexplained losses or zero coverage.

Save review decisions separately alongside `review.json`. If an input changes, rerun the affected steps before staging.

## 05. Build and verify the new reference

```bash
python -m aavc.stage_clinvar "$release" --name "$name" --threads 8
python -m aavc verify "$name"
python -m aavc audit "$name"
```

The builder uses the parent ID in `review.json`, even if the active selection has changed. It verifies the evidence and gene summary hashes, recomputes the summaries and modifies a private copy of the core. The new reference is inactive.

- Each ClinVar allele–gene pair retains its selected transcript and consequence. The five gene metrics apply to every transcript row with that ENSG. The builder clears obsolete values and adds missing ENSG–ENST pairs from `exons` for genes with current evidence.
- pLI, LOEUF, missense Z and HI stay on their original rows. New rows have null constraints. The eight other core tables and all four annotation files retain the parent data, including `exons.highest_freq` and `repeats.pat_vars`.

Inspect `profile.clinvar_update` in `references/$name/manifest.json`. Compare the evidence totals and counts of genes with available metrics against step 03. Under `gene_metrics`, distinguish genes from transcript rows.

| Counts | What to check |
| --- | --- |
| `selected_exon_pairs`, `alternate_exon_pairs`, `added_rows` | Coverage of selected and alternate transcripts and the number of new metric rows |
| `missing_exon_keys`, `plp_without_exons` | Distinct gene–transcript pairs missing exon mappings and affected P/LP records |
| `lost_frequency`, `lost_lof_fraction` | Parent transcript rows that lost a previously available measurement |

## 06. Compare, activate and roll back

Run the example against both releases using the same classifier and input.

```bash
mkdir -p runs
python -m aavc run examples/annotated.vcf --vcf-mode --no-cache \
  --release "$parent" --output "runs/$name-parent.tsv"
python -m aavc run examples/annotated.vcf --vcf-mode --no-cache \
  --release "$name" --output "runs/$name.tsv"
python -m aavc.compare "runs/$name-parent.tsv" "runs/$name.tsv"
```

The comparison exits 0 for a match, 1 for differences or failed rows, and 2 for input or comparison errors. Repeat with independently reviewed variants covering shared alleles in different genes, alternate transcripts, indels, splice calls, both strands and unaffected controls. Use distinct output paths. Investigate errors and unexpected changes in coverage, criteria, scores and classifications. Confirm that direct ClinVar evidence stays with its gene. If corrections are needed, stage the next build under an unused name.

After accepting the results, save both release IDs and the comparison records. Activate the new reference explicitly.

```bash
python -m aavc use "$name"
python -m aavc list
```

To roll back, run `python -m aavc use "$parent"` with the saved parent ID. Selection verifies the reference and switches `CURRENT` atomically. Existing jobs keep their original release. Keep both reference directories intact.

Archive the downloads, notebook inputs and outputs, VEP results, step 03 evidence and review notes separately for reproducibility. For distribution, use the installed reference files described in [Managing AAVC reference data](DATABASE.md).
