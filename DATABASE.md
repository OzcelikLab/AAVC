# AAVC reference data

For a first installation, follow the [download and verification steps](README.md#install-the-grch38-reference). Only [AAVC-v2-GRCh38.zip](https://zenodo.org/records/25720721/files/AAVC-v2-GRCh38.zip?download=1) is required for classification. The [benchmark archives](README.md#reproducing-the-benchmarks) are separate.

## What is installed

`references/GRCh38-v2/` contains the core DuckDB database with ClinVar evidence from **15 December 2026** and four Parquet files for FuncVEP, Pangolin, phyloP and gnomAD. AAVC reads them locally.

`references/CURRENT` selects the active release. Each release’s `RELEASE.sha256` identifies its manifest. Keep these files intact. The [download checksums](https://zenodo.org/records/25720721/files/SHA256SUMS.txt?download=1) cover the ZIPs.

```bash
python -m aavc list
python -m aavc verify
```

## Use a reference on another drive

Extract the verified ZIP into an empty directory on the other drive. Pass the resulting `references/` directory to AAVC. This example assumes the drive is mounted at `/data`.

```bash
unzip -qn downloads/AAVC-v2-GRCh38.zip -d /data
python -m aavc verify --references /data/references
python -m aavc run examples/annotated.vcf --vcf-mode \
  --references /data/references --output runs/external.tsv
```

## Manage releases

Follow the [ClinVar update guide](CLINVAR_UPDATE.md) to build and review a new release. To import a release into an existing installation, extract the verified archive separately and supply the incoming `references/` directory and an unused local name, for example `python -m aavc import-release /data/references --name GRCh38-v2`. Keep only one copy of each release ID in a store.

- To test one run without changing the default, add `--release GRCh38-v2` or use the full release ID.
- To select an installed release or roll back, run `python -m aavc use GRCh38-v2` with the desired name. Keep the previous release until you have checked the new results.

## Data sources and terms

See the [Zenodo record](https://doi.org/10.5281/zenodo.25720721) for the dataset licence. Third-party resources retain their own terms.

- [İnan, AAVC databases v1](https://doi.org/10.5281/zenodo.17674475) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Tabular files were combined and converted to DuckDB. AAVC v2 updated [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) records and gene summaries and retained qualifying in-trans observations from the parent reference.
- [Wagner and Neverov, Pangolin precomputed scores v1](https://doi.org/10.5281/zenodo.15649338) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Masked GRCh38 SNV predictions were converted to Parquet with normalized chromosomes and gene IDs. Ambiguous `REF=N` records were excluded. See [Zeng and Li](https://doi.org/10.1186/s13059-022-02664-4) for the method.
