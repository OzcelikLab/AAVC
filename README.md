# AAVC v2

**Automated ACMG-based Variant Classifier** (AAVC) classifies human GRCh38 variants and reports the ACMG/AMP evidence behind each call. Give it a list of variant IDs or a VCF. AAVC runs Ensembl VEP locally, retrieves reference annotations and scores each eligible allele–gene pair separately.

**[What’s new in v2](CHANGELOG.md)** · The [v1 branch](https://github.com/OzcelikLab/AAVC/tree/v1) and [v1.0.0 tag](https://github.com/OzcelikLab/AAVC/tree/v1.0.0) preserve the code accompanying the [original publication](https://doi.org/10.1016/j.gim.2026.102624).

[Quick start](#quick-start) · [Inputs](#input-formats) · [Results](#reading-the-results) · [Scoring](#scoring) · [Performance](#cache-and-parallel-processing) · [Benchmarks](#benchmark-results) · [Reference data](DATABASE.md) · [Citation](#citation) · [License](#license)

## Quick start

Use Bash on Linux with Git, Conda, GNU Wget, `sha256sum` and ZIP64-compatible `unzip`. For a new VEP installation, the supplied installer also needs local Docker access.

| If you want to… | What to install |
|---|---|
| Classify [variant IDs](#variant-ids) or a [raw VCF](#raw-vcf) | Conda environment, Ensembl VEP and AAVC reference |
| Score a [VEP-annotated VCF](#annotated-vcf) or [prepared TSV](#prepared-tsv) | Conda environment and AAVC reference |
| [Reproduce the benchmarks](#reproducing-the-benchmarks) from saved predictions | Conda environment, notebook dependencies and two benchmark downloads |

### Create the Conda environment

Clone the repository into a new directory, or open the root of your existing v2 checkout.

```bash
git clone https://github.com/OzcelikLab/AAVC.git AAVC-v2
cd AAVC-v2
```

```bash
conda create -n aavc --override-channels -c conda-forge python=3.10 pip -y
conda activate aavc
python -m pip install -r requirements.txt
python -m aavc --version
```

Run commands from the project root. In a new terminal, reactivate the environment with `conda activate aavc`.

### Install Ensembl VEP

**Variant IDs and raw VCFs require VEP.** If you already have a compatible offline VEP installation with its human GRCh38 cache and FASTA, keep it. For annotated VCFs and prepared tables, go straight to the [AAVC reference](#install-the-grch38-reference).

For a new installation, run the helper under the same account you will use for AAVC.

```bash
docker info && bash scripts/install_vep_for_aavc.sh
```

The helper downloads [Ensembl VEP 114.2](https://hub.docker.com/r/ensemblorg/ensembl-vep/tags?name=release_114.2), the release 114 human GRCh38 cache and FASTA, then tests an offline annotation. It installs the launcher at `~/ensembl-vep/vep` and data under `~/.vep/homo_sapiens/114_GRCh38/`. Keep Docker running when using this launcher. Annotation runs offline.

<details>
<summary>Existing installations and custom paths</summary>

AAVC first checks `--vep-path`, then `~/ensembl-vep/vep`, then `vep` on your `PATH`. The installer preserves existing launchers. Preview the paths with `bash scripts/install_vep_for_aavc.sh --dry-run`. To install elsewhere, use a new directory. After installing the AAVC reference, run the classifier with the paths printed by the installer.

```bash
bash scripts/install_vep_for_aavc.sh --prefix "$HOME/aavc-vep"

# After installing the AAVC reference
python -m aavc run examples/variants.txt \
  --vep-path "$HOME/aavc-vep/ensembl-vep/vep" \
  --vep-cache-dir "$HOME/aavc-vep/.vep" \
  --fasta "$HOME/aavc-vep/.vep/homo_sapiens/114_GRCh38/Homo_sapiens.GRCh38.dna.toplevel.fa.gz" \
  --vep-version 114.2 --output runs/custom.tsv
```

The `--vep-version` label records the version for provenance and cache reuse. The launcher, cache and FASTA paths determine which installation runs. If several FASTAs are available, AAVC picks the highest numbered matching release unless you set `--fasta`.

For a native installation, see the [Ensembl VEP guide](https://www.ensembl.org/info/docs/tools/vep/script/vep_download.html).

</details>

### Install the GRCh38 reference

All classification modes use the [GRCh38 reference](https://zenodo.org/records/25747758/files/AAVC-v2-GRCh38.zip?download=1) with ClinVar data from **15 December 2026**. Allow **about 18 GB** for the ZIP and extracted reference together, plus space for VEP, working files and results.

Run this block once in a fresh checkout. It resumes interrupted downloads, checks the [published SHA-256](https://zenodo.org/records/25747758/files/SHA256SUMS.txt?download=1) before extraction and verifies the installed files. If you already have an active reference, see [Managing reference data](DATABASE.md) before installing another.

```bash
(
  set -e
  mkdir -p downloads
  archive=downloads/AAVC-v2-GRCh38.zip
  wget -c -O "$archive" 'https://zenodo.org/records/25747758/files/AAVC-v2-GRCh38.zip?download=1'
  echo "dfaa6b153c150a48076d4eb47b1eb521d4e747ad4d1381f7eebd5f53f09dca9c  $archive" | sha256sum -c -
  unzip -qn "$archive"
  python -m aavc verify
)
```

Verification checks **five file hashes, ten tables and four views**. The archive includes `references/CURRENT`, so the reference is ready to use. You can remove the downloaded ZIP after verification.

### Classify example variants

With VEP installed, run the [two example variants](examples/variants.txt) through preparation and classification.

```bash
python -m aavc run examples/variants.txt --output runs/example.tsv
head -n 3 runs/example.tsv
```

### Parallel processing

AAVC automatically parallelizes variant annotation and scoring. By default, it uses up to **8 VEP forks, 4 scoring workers and 8 DuckDB threads**, depending on the CPUs available. The defaults are usually sufficient for small variant lists.

For a large cohort on a machine with 16 available CPUs and enough memory, try the following settings. Replace `variants.txt` with your variant list.

```bash
python -m aavc run variants.txt \
  --vep-forks 16 --workers 16 --threads 16 \
  --output runs/results.tsv
```

VEP and scoring run in separate phases. See [Cache and parallel processing](#cache-and-parallel-processing) for batch sizes, memory use and temporary storage.

### Check the installation without VEP

To test the reference and scorer, use the bundled [annotated VCF](examples/annotated.vcf).

```bash
python -m aavc run examples/annotated.vcf --vcf-mode --no-cache --output runs/annotated.tsv
python -m json.tool runs/annotated.tsv.run.json
```

With the supplied reference and default scoring settings, the annotated example returns two APOE calls, `VUS-LOW` (0 points) and `VUS-MID` (2 points). Check that `counts.errors` and `counts.nonfinite_probabilities` are both zero. These examples use illustrative annotations.

## Input formats

Use one-based GRCh38 coordinates. AAVC creates output directories as needed. Choose a new output filename to keep an earlier result.

### Variant IDs

Supply a text file with one `CHROM-POS-REF-ALT` per line. This example creates a one-line file and classifies the variant.

```bash
printf '19-44908684-T-A\n' > single.txt
python -m aavc run single.txt --output runs/single.tsv
```

AAVC also accepts a `chr` prefix, colon-separated IDs and four whitespace-separated fields in the same order. Use chromosomes 1–22, X, Y or MT. An rsID or HGVS expression alone is insufficient. Prefer anchored VCF alleles for indels. Compact IDs also accept a dot for an empty allele.

AAVC splits alternate alleles, removes duplicate variants and runs VEP with `--pick_allele_gene`. It retains one eligible Ensembl transcript (ENST) per allele and gene. An allele that overlaps multiple genes can therefore produce several result rows.

### Raw VCF

Pass the VCF directly. Both VCF modes accept plain text, gzip and BGZF files with a standard tab-delimited `#CHROM` header.

```bash
python -m aavc run family.vcf.gz --output runs/family.tsv
```

If the VCF includes named samples and genotypes, AAVC also writes a [carrier workbook](#clinician-review-table).

### Annotated VCF

Use `--vcf-mode` when the VCF already contains VEP annotations. Add `--prepared-output` to save the intermediate table for inspection or rescoring.

```bash
python -m aavc run examples/annotated.vcf --vcf-mode \
  --prepared-output runs/annotations.tsv --output runs/from_vcf.tsv
```

The `CSQ` header must describe the field order. Include the allele, consequence, gene symbol, ENSG, ENST, biotype, HGVSc and HGVSp for one selected transcript per allele and gene. For multiallelic sites, use VEP [`--allele_number`](https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html) to preserve the original ALT index. Without `ALLELE_NUM`, AAVC needs a unique match to the full or trimmed ALT.

### Prepared TSV

Rescore the table from the preceding example without running VEP or repeating annotation lookups.

```bash
python -m aavc run runs/annotations.tsv --prepared-mode \
  --deactivate-PP5-BP6 --output runs/rescored.tsv
```

<details>
<summary>Required fields and switching FuncVEP models</summary>

See [examples/prepared.tsv](examples/prepared.tsv). The first four columns must be `CHROM`, `POS`, `REF` and `ALT`, in that order. Include `gene`, `ensg_id`, `enst_id`, `nt_change`, `aa_change`, `effect`, `funcvep_score`, `pangolin`, `phylop`, `grpmax` and `nhomalt`.

Identify the score with `funcvep_model`. AAVC accepts untagged scores for CTE only. To change models, supply the matching score column or reload scores from the reference. The following example keeps the supplied phyloP, Pangolin and population data.

```bash
python -m aavc run runs/annotations.tsv --prepared-mode --predictor CTI \
  --funcvep-path references/GRCh38-v2/funcvep.parquet --output runs/cti.tsv
```

Leave missing scores blank. You can supply the scalar `pangolin` value or all four signed components. When both are present, they must agree. If component columns exist, provide all four values for a scored row and leave all five fields blank for a missing prediction.

</details>

## Reading the results

The main TSV contains one row per selected allele–gene pair. Use `annotation_id` to match rows across runs. Row order can change and variants without an eligible transcript can be absent.

| Fields | Interpretation |
|---|---|
| `id`, `annotation_id`, `enst_id` | Genomic allele, allele plus Ensembl gene ID, and selected transcript |
| `ACMG_class`, `ACMG_score` | Classification and signed point total |
| `ACMG_criteria`, `ACMG_flags` | Applied criteria with strengths and supporting information for review |
| `ACMG_probability` | Model posterior probability, distinct from individual disease risk |
| `AAVC_status`, `AAVC_error` | Scoring status and error description |
| `protein_loss_pct`, `protein_loss_basis` | Estimated percentage of native protein lost and how it was calculated |
| `AAVC_seconds` | Time spent scoring the annotation |

Each results file has a companion `.run.json` report with software versions, reference ID, settings, file hashes, counts, cache hits and timings. **A completed run can contain failed annotations.** Review the error and nonfinite probability counts before interpreting results.

<details>
<summary>Point thresholds and protein loss</summary>

| Points | Classification |
|---|---|
| ≤ −7 | `BENIGN` |
| −6 to −1 | `LIKELY_BENIGN` |
| 0 to 1 | `VUS-LOW` |
| 2 to 3 | `VUS-MID` |
| 4 to 5 | `VUS-HIGH` |
| 6 to 9 | `LIKELY_PATHOGENIC` |
| ≥ 10 | `PATHOGENIC` |

VUS means variant of uncertain significance. Predicted nonsense-mediated decay counts as 100% protein loss by convention. Other estimates use a SpliceVault fraction or the native sequence affected from the truncation onward. For a blank percentage, consult `protein_loss_basis` to distinguish an unknown, conflicting or inapplicable estimate from an error.

</details>

### Clinician review table

For a VCF with named samples and at least one record containing `GT`, AAVC also writes `runs/family.clinician.xlsx` when the main output is `runs/family.tsv`. Each row links one carrier to an allele and gene. Look for the sample ID in `IID`, the ALT-specific genotype label in `allele` and the original genotype in `GT`.

| Option | Review output |
|---|---|
| `--clinician-format xlsx` (default) | Excel workbook |
| `--clinician-format tsv` | Tab-separated text, compressed if the main output ends in `.gz` |
| `--clinician-format both` | Both formats |
| `--no-clinician-output` | Skip the carrier table |

Use `--clinician-output PATH` for a custom name. The workbook preserves leading zeros and genotype separators. Large workbooks continue on additional sheets.

<details>
<summary>Carrier selection and all 34 review columns</summary>

| Fields in file order | Meaning |
| --- | --- |
| `IID`, `allele` | VCF sample name and ALT-specific label. Diploid `0/1` is `het`, `1\|1` is `hom` and `1/2` is `het` for each ALT. Other ploidies use `haploid` or `polyploid`. |
| `id`, `gene`, `effect`, `nt_change`, `aa_change` | Scored allele, selected gene, consequence, nucleotide change and amino acid change. |
| `ACMG_class`, `ACMG_score`, `ACMG_criteria`, `ACMG_flags`, `ACMG_probability` | Classification, points, applied criteria, review flags and probability from the scored annotation. |
| `AAVC_status`, `AAVC_error` | Whether scoring completed and any reported error. |
| `funcvep_score`, `pangolin`, `grpmax`, `nhomalt`, `protein_loss_pct` | Prediction scores, population frequency, homozygote count and estimated protein loss in percentage points. |
| `ensg_id`, `enst_id` | Ensembl gene and transcript IDs. Use `id` with `ensg_id` to locate the annotation in the standard TSV. |
| `carrier_count`, `sample_count`, `freq` | Distinct carriers of this ALT, all samples in the header and their ratio. The denominator includes missing calls. This carrier fraction is separate from population frequency (`grpmax`). |
| `alt_index`, `alt_copies`, `ploidy` | One-based ALT index, copies of this ALT and total alleles in the call. |
| `DP`, `GQ`, `AD`, `FT`, `FILTER`, `QUAL` | Sample depth, genotype quality, original per-allele depths, sample filter, site filter and site quality when available. Use `alt_index` to read `AD` after its reference depth. |
| `GT` | Original VCF genotype including the original separators. |

Only complete calls carrying the alternate allele produce rows. AAVC skips reference-only, missing and partial calls, records without `GT` and placeholder alleles. Repeated calls count once. Conflicting ALT dosages or ploidies for a carrier stop the run. If no carriers qualify, the review table contains only its header.

Genotypes come from the current VCF, including on cache hits. The `clinician` section of the run report records counts and file hashes.

</details>

**For research use.** Review genotype quality, scoring status and supporting evidence before interpreting a result. AAVC applies no disease panel or genotype quality filter.

## Scoring

| Setting | Default | Other options |
|---|---|---|
| FuncVEP missense model | CTE | `--predictor CTI` or `--predictor SP` |
| ClinVar PP5 and BP6 | On | `--deactivate-PP5-BP6` |
| Population rarity PM2 | Off | `--activate-PM2` |
| Pangolin splice evidence | Scored | `--pangolin-mode report-only` |

This example uses FuncVEP-CTI with the evidence settings from the benchmarks.

```bash
python -m aavc run examples/variants.txt --predictor CTI \
  --deactivate-PP5-BP6 --output runs/example_cti.tsv
```

### ClinVar and population evidence

AAVC matches ClinVar records by chromosome, position, REF, ALT and Ensembl gene ID. The [ClinVar update workflow](CLINVAR_UPDATE.md) describes how submissions are combined into a classification and review status for each allele–gene pair.

Transcripts from the same gene share the ClinVar-derived frequency cutoff, homozygote count and missense and loss-of-function fractions. Constraint values remain transcript-specific. For the query allele, `grpmax` is the maximum gnomAD 95% filtering allele frequency and `nhomalt` is the homozygote count. Unmatched gnomAD lookups default to zero. Check coverage and allele representation before interpreting a zero.

### Splicing predictions

AAVC matches [masked Pangolin SNV predictions](https://doi.org/10.5281/zenodo.15649338) by allele and gene. The `pangolin` column reports the larger of the predicted gain and the absolute loss. For example, a gain of +0.43 and a loss of −0.87 give a score of **0.87**. The signed `pangolin_gain_score` and `pangolin_loss_score` fields retain both changes. The `pangolin_gain_pos` and `pangolin_loss_pos` fields give offsets within 50 nucleotides of the variant.

| Pangolin score | Splice evidence before combining with FuncVEP |
|---|---|
| 0 to 0.05 inclusive | `BP4_M` (−2 points) |
| Above 0.05 and below 0.15 | Indeterminate |
| 0.15 to 1 inclusive | `PP3_M` (+2 points) if eligible |
| Missing or unsupported | Unknown |

**Canonical splice sites.** For single-nucleotide variants at donor +1/+2 or acceptor −1/−2 positions, AAVC reports the Pangolin score but excludes splice-based PP3. An independent missense prediction can still support PP3.

A measured zero counts as low. A missing value supplies no splice prediction points. Use `--pangolin-bp4-max` and `--pangolin-pp3-min` to change the inclusive cutoffs.

<details>
<summary>How missense and splice evidence interact</summary>

For a variant with both missense and splice consequences, AAVC evaluates the models separately and awards at most one prediction criterion. When the canonical splice-site rule excludes a high Pangolin score, use the intermediate column below.

| FuncVEP evidence | Low Pangolin | Intermediate Pangolin | High Pangolin | Missing Pangolin |
|---|---|---|---|---|
| PP3 | FuncVEP PP3 | FuncVEP PP3 | Stronger PP3 once | FuncVEP PP3 |
| BP4 | Weaker BP4 once | None | `PP3_M` | None |
| Indeterminate or missing | None | None | `PP3_M` | None |

Strength is the absolute point weight. A mixed call with `BP4_S` and `BP4_M` receives `BP4_M`. A call with `PP3_S` and `BP4_M` receives `PP3_S`. Mixed calls never receive BP7. In `report-only` mode, AAVC reports Pangolin scores and uses FuncVEP alone for mixed calls.

- Missense variants without a splice consequence use FuncVEP. A high Pangolin score alone cannot trigger PP3 for a purely synonymous or intronic annotation without a splice consequence.
- Eligible synonymous or intronic SNVs can receive `BP7_P` when BP4 applies and the position and evidence checks pass. Synonymous BP7 excludes the first base and the last three bases of each exon. Intronic SNVs need adjacent flanking exons and must be at least 7 bases past the donor exon and 21 bases before the acceptor exon. A matching SpliceVault record, PS1 or a selected loss candidate blocks BP7.
- For noncanonical splice consequences without an annotated splice event, a high Pangolin score triggers a local PS1 comparison even when FuncVEP supplies the stronger PP3. Canonical and annotated splice events can trigger the search independently. Review the comparator variant and predicted RNA effect before relying on splice PS1.

</details>

## Cache and parallel processing

AAVC caches reusable evidence in `cache/aavc_evidence.sqlite3`. Compatible cache hits can skip VEP and reference lookups. AAVC still applies the selected predictor and scoring options on each run. Use `--no-cache` to disable reads and writes, or `--cache PATH` to keep a separate cache for a project.

Keep the cache and temporary files on fast local storage. **Protect input files, results, logs and caches as sensitive data.** The cache tracks changes to the Python source and relevant reference files. If you replace VEP plugins or VEP data in place, set a new `--cache-tag`.

<details>
<summary>Worker counts, chunk sizes and temporary storage</summary>

| Option | Default | Controls |
|---|---|---|
| `--vep-forks` | Up to 8 | VEP processes for raw inputs |
| `--workers` | Up to 4 | Python scoring processes |
| `--threads` | Up to 8 | DuckDB threads during preparation, then shared across workers |
| `--chunk-size` | 250,000 | Unique raw alleles, selected VCF annotations or prepared rows per chunk |
| `--batch-size` | Automatic | Uncached annotations per scoring task |
| `--annotation-chunk-size` | 1,000,000 | Maximum matched rows fetched at once during annotation joins |

The first three defaults respect the available CPU count. VEP and scoring run in different phases. Each scoring worker uses at least one DuckDB thread. With multiple workers, AAVC targets two scoring tasks per worker per full chunk, with 2,048 to 16,384 annotations per task. A single worker defaults to 16,384. Small or cached chunks can use fewer workers.

Use `--temp-dir runs/tmp` to set the temporary directory and a filename ending in `.tsv.gz` for compressed results. Check `execution.batch_size` and `counts.workers_used` in the run report. To repeat a run, keep the report, input, software revision and VEP configuration. Use `--release` to select a reference by name or full release ID.

</details>

## Benchmark results

Both v2 models made fewer uncertain calls than v1 on the labeled ClinGen and ClinVar benchmarks. Among allele–gene pairs scored by all three runs, **over 99.6% of definitive calls agreed with the reference direction** for each v2 model on each dataset. Definitive calls are pathogenic or likely pathogenic (P/LP) and benign or likely benign (B/LB).

We reran the [v1 GitHub implementation](https://github.com/OzcelikLab/AAVC/tree/v1.0.0) with REVEL and SpliceAI. AAVC v2 used FuncVEP-CTE or FuncVEP-CTI with Pangolin. All runs retained the natural class distribution and disabled PP5, BP6 and PM2.

### Concordance

Each comparison uses the allele–gene pairs scored by all three runs. **Strict concordance** counts a match when a P/LP or B/LB prediction agrees with the reference direction. **Expanded concordance** also counts VUS-H toward the pathogenic direction and VUS-L toward the benign direction. VUS-M remains uncertain. Both measures keep every shared pair in the denominator.

| Reference | Shared pairs | Concordance | AAVC v1 | v2 CTE | v2 CTI |
|---|---:|---|---:|---:|---:|
| [ClinGen](notebooks/05_benchmark_clingen.ipynb) | 5,344 | Strict | 75.51% | 86.32% | 87.50% |
| ClinGen | 5,344 | Expanded | 94.27% | 94.91% | 95.30% |
| [ClinVar](notebooks/06_benchmark_clinvar.ipynb) | 1,606,385 | Strict | 38.34% | 85.91% | 86.20% |
| ClinVar | 1,606,385 | Expanded | 97.63% | 97.13% | 97.29% |

On ClinVar, most of the gain in strict concordance came from additional B/LB calls that agreed with the reference. Expanded concordance was slightly lower for both v2 models.

### Resolution of v1 VUS calls

Of the pairs labeled P/LP or B/LB by ClinVar, AAVC v1 classified **987,458** as variants of uncertain significance (VUS). AAVC v2 made definitive calls for **80.35%** of these pairs with CTE and **80.73%** with CTI. Of these new calls, **99.81%** (CTE) and **99.84%** (CTI) agreed with ClinVar.

The diagram also includes **2,263,835 shared pairs labeled VUS by ClinVar**. In this separate cohort, [definitive call rates](results/benchmarks/clinvar/20261215/tables/vus/resolution.tsv) were 56.80% for v1, 60.22% for CTE and 53.98% for CTI. These pairs have no definitive reference direction and are excluded from the agreement percentages above.

[![Classification flows from ClinVar through AAVC v1 to AAVC v2 with FuncVEP-CTE across 3,870,220 shared allele–gene pairs](results/benchmarks/clinvar/20261215/figures/clinvar_sankey_cte.png)](results/benchmarks/clinvar/20261215/figures/clinvar_sankey_cte.svg)

[View CTE as SVG](results/benchmarks/clinvar/20261215/figures/clinvar_sankey_cte.svg) · [View CTI](results/benchmarks/clinvar/20261215/figures/clinvar_sankey_cti.png) · [Flow counts (TSV)](results/benchmarks/clinvar/20261215/tables/sankey_counts.tsv)

### End-to-end runtime

We timed each configuration once, including input preparation, classification and output.

- **[ClinGen](results/benchmarks/clingen/202410/tables/speedup.tsv) (5,421 alleles).** With caching disabled, v2 CTE took 35 seconds with 72 workers, compared with 37 minutes 39 seconds for serial v1 (**64.49× faster**). With one worker each, v2 CTE was **11.78× faster**.
- **[ClinVar](results/benchmarks/clinvar/20261215/tables/speedup.tsv) (1,718,906 alleles).** Both pipelines requested 72 workers. We used an external wrapper to parallelize v1. Relative to v1, v2 CTE was **10.36× faster** with caching disabled and **22.82× faster** with a populated cache. The latter comparison excludes the initial cache build.

### Reproducing the benchmarks

Start with the [Conda environment](#create-the-conda-environment). These notebooks use saved predictions and recorded runtimes. You can skip VEP and the GRCh38 reference download.

```bash
python -m pip install -r requirements-notebooks.txt
```

Download the [benchmark inputs](https://zenodo.org/records/25747758/files/AAVC-v2-benchmark-inputs.zip?download=1) and [saved classifications](https://zenodo.org/records/25747758/files/AAVC-v2-benchmark-scores.zip?download=1) (about 240 MB combined). They extract into `data/processed/` and `runs/`. Use a fresh checkout. Existing files in `runs/` and `data/processed/` are skipped during extraction.

```bash
(
  set -e
  mkdir -p downloads
  cd downloads
  base=https://zenodo.org/records/25747758/files
  inputs=AAVC-v2-benchmark-inputs.zip
  scores=AAVC-v2-benchmark-scores.zip
  wget -c -O "$inputs" "$base/$inputs?download=1"
  wget -c -O "$scores" "$base/$scores?download=1"
  echo "05905dc24c65dc64a25bfdafd9c1527a4afd3b5bada6e3637c1057ae3c17c6e5  $inputs" | sha256sum -c -
  echo "1d6bff7fdca2e1eb058af5295bfc0323312507715a8ad0582e4675feec9b5308  $scores" | sha256sum -c -
  unzip -qn "$inputs" -d ..
  unzip -qn "$scores" -d ..
)
```

Launch JupyterLab from the project root.

```bash
python -m jupyterlab
```

Use the Python kernel from the `aavc` environment. Run all cells in each notebook in the order below.

| Notebook | What it reproduces |
|---|---|
| [05 · ClinGen](notebooks/05_benchmark_clingen.ipynb) | Published concordance, v1 and v2 comparisons, criteria changes and speedups |
| [06 · ClinVar](notebooks/06_benchmark_clinvar.ipynb) | Labeled performance, VUS resolution, criteria changes and speedups |
| [07 · Sankey plots](notebooks/07_clinvar_sankey.ipynb) | Classification flows for CTE and CTI |

The notebooks write tables and figures under [results/benchmarks](results/benchmarks). The runtime comparisons use the measurements in each dataset’s `runtime/` directory.

## Troubleshooting

| Symptom | What to check |
|---|---|
| Download interrupted or checksum failed | Rerun the download block to resume. If a completed file fails its checksum, move that ZIP aside and download it again before extracting. |
| No selected release or verification failed | Run `python -m aavc list` and check [reference installation](DATABASE.md). |
| VEP or HGVS error | Check the launcher, human GRCh38 cache, FASTA and Docker access if using the bundled launcher. Use `--work-dir runs/debug` to retain VEP files. |
| Unexpected row counts | Compare `annotation_id` values, transcript eligibility, duplicate IDs and ALT assignments. Check `AAVC_status` and `AAVC_error`. |

For all options, run `python -m aavc --help` or `python -m aavc run --help`. To refresh ClinVar, follow the [ClinVar update guide](CLINVAR_UPDATE.md).

## Citation

If you use AAVC v2 in your research, please cite the following publications:

- **AAVC** — İnan et al. (2026). [AAVC: An automated framework for high-accuracy ACMG-based variant classification](https://doi.org/10.1016/j.gim.2026.102624). *Genetics in Medicine*.
- **FuncVEP** — Kayaalp et al. (2026). [Prediction of human missense variant effects from functional evidence](https://doi.org/10.1038/s41588-026-02727-3). *Nature Genetics*.
- **Pangolin** — Zeng and Li (2022). [Predicting RNA splicing from DNA sequence using Pangolin](https://doi.org/10.1186/s13059-022-02664-4). *Genome Biology*.

If you use the reference data or benchmark datasets, please also cite the [AAVC v2 dataset on Zenodo](https://doi.org/10.5281/zenodo.25747758).

For reproducibility, report the AAVC version, reference ID, FuncVEP model and scoring options used.

## License

AAVC is distributed under the [PolyForm Strict License 1.0.0](LICENCE).

**Commercial use requires separate permission.** Redistribution, modification and the creation of derivative works are also restricted.

Reference datasets and third-party resources are subject to their respective licensing terms. See [Data sources and terms](DATABASE.md#data-sources-and-terms) for details.