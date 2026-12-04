# BodyClocks data and analysis pipeline

This repository contains the R code and input data used to process the publicly available
circadian transcriptomic datasets included in the [BodyClocks](https://www.bodyclocks.org) 
web application and to reproduce the analyses presented in the accompanying manuscript.

[BodyClocks](https://www.bodyclocks.org) brings together datasets generated in different 
tissues, laboratories and experimental systems so that their rhythmic transcriptomes can
be explored and compared in a consistent format. This workflow performs the dataset-specific
pre-processing and rhythmicity analyses, adds functional annotations and STRING association 
networks, and generates both the app-ready data and the manuscript figures and supplementary 
tables.

The workflow begins with gene-level count or expression matrices supplied in data/raw/.
FASTQ quality control, trimming and genome alignment for newly generated sequencing 
data are described in the manuscript but are not performed within this repository.

## Repository contents

- `analysis/` — dataset-processing notebooks and manuscript comparison analyses.
- `R/` — shared functions for input/output, validation, annotation, BioMart and
  STRINGdb processing.
- `data/raw/` — input count and expression matrices, with large files managed by
  Git LFS.
- `data/meta/` — sample metadata.
- `data_manifest.csv` — input-file provenance, accession information and SHA-256
  checksums.
- `config/output_manifest.csv` — expected data products for the BodyClocks app.
- `results/publication_figures/` — manuscript figures and supplementary tables.
- `docs/` — data-source, environment, script-inventory and archival documentation.

The [script inventory](docs/script_inventory.md) lists the inputs, outputs and
external services used by each analysis.

## Installation

The reproducible environment combines conda, which supplies R and system
libraries, with renv, which pins R package versions. Install conda and Git LFS,
then run:

```sh
git lfs install
git lfs pull
conda env create -f environment.yml
conda activate bodyclocks_data
Rscript -e "renv::restore()"
```

The environment is based on R 4.5.2. See [environment documentation](docs/environment.md)
and `renv.lock` for the complete software specification.

## Reproducing the analysis

Run a structural validation before starting the analyses:

```sh
Rscript run_analysis.R --dry-run
```

Run the focused offline test for the background-aware enrichment schema and
STRING request contract with:

```sh
Rscript tests/test_enrichment_backgrounds.R
```

To reproduce the manuscript comparison figures and supplementary tables:

```sh
Rscript run_analysis.R --scripts=paper --fail-fast
```

The `paper` target runs all mouse dataset-processing scripts required by the
cross-dataset analysis; it does not process the baboon atlas. It then renders
the focal chondrocyte/cartilage comparison and runs the mouse pairwise-similarity
analysis that generates Figures 1E and 1F. The pairwise analysis applies its
configured exclusions to knockout datasets and xiphoid cartilage. Results are
written to `results/publication_figures/`.

To process every configured dataset and generate all app and publication data
products:

```sh
Rscript run_analysis.R --fail-fast
```

Individual analyses can be selected by their identifiers. For example:

```sh
Rscript run_analysis.R --scripts=03,09 --fail-fast
```

The standalone cross-dataset similarity analysis can be run after its required
dataset outputs have been generated:

```sh
Rscript run_analysis.R --scripts=pairwise --fail-fast
```

Generated reports, intermediate tables, caches and app-ready RDS files are
written below `results/`. Only publication-ready outputs are retained in version
control.

Each app network dataset includes enrichment results for two alternative
backgrounds: genes retained for rhythmicity testing in that dataset and all
proteins available for the species in STRING. Both variants use STRING v12.0,
FDR <= 0.05 and the GO Biological Process, KEGG, Reactome and WikiPathways
categories. The background-aware enrichment bundle is stored alongside the
network RDS files; the unsuffixed enrichment files retain the all-STRING result
for compatibility with earlier versions of the app.

After regenerating every dataset, validate the complete app artifact set and,
when the application repository is checked out alongside this repository,
synchronize it with:

```sh
Rscript -e 'source("R/validation_utils.R"); validate_rds_exists()'
rsync -a results/shiny_data/ ../BodyClocks_app/data/
cd ../BodyClocks_app
Rscript -e 'FORCE_RECOMPUTE <- TRUE; source("precompute_positions.R")'
```

The position-precomputation step is required after synchronisation. It opens a
temporary Shiny app in a browser and saves stable layouts for both STRING
confidence thresholds; keep the browser window open until it finishes. The
forced run refreshes existing position files that `rsync` leaves in place.

Fitted expression curves may optionally be cached in advance, although this is
computationally intensive:

```sh
Rscript -e 'source("precompute_curves.R")'
```

The application remains fully functional without curve caches and fits selected
genes on demand.

## External resources and reproducibility

Some analyses query Ensembl BioMart and STRING v12.0, so an internet connection
is required when the corresponding cached annotations are unavailable. The
dataset-specific STRING enrichment requests use the unique genes that passed
the dataset's preprocessing filters and were supplied to RAIN as their
background; the rhythmic foreground retains the thresholds documented in each
analysis script. Shared wrappers retry transient failures and stop rather than
silently returning partial annotations. For long-term reproducibility, release
archives include redistributable input matrices, metadata, manifests,
environment files and final publication outputs; inputs that cannot be
redistributed are instead identified by accession and retrieval details.

The machine-readable data inventory is `data_manifest.csv`; source information
is described further in the [data-source documentation](docs/data_sources.md).
The analysis uses stable Ensembl identifiers for cross-dataset comparisons where
available and supplies MGI or external gene symbols for display.

## Related resources

- Web application: [BodyClocks.org](https://www.bodyclocks.org)
- Application source code: [Michal0110/BodyClocks_app](https://github.com/Michal0110/BodyClocks_app)
- Analysis source code: [Michal0110/BodyClocks_data](https://github.com/Michal0110/BodyClocks_data)

## Citation

If you use this workflow or its processed data, please cite the associated
publication and the archived software release. Machine-readable citation
metadata are provided in [`CITATION.cff`](CITATION.cff).

## License

The repository's analysis code is released under the [MIT License](LICENSE).
Third-party input datasets and reference resources are not relicensed and remain
subject to their original providers' terms. Their provenance and accession
information are recorded in the [data-source documentation](docs/data_sources.md)
and `data_manifest.csv`.

## Manuscript revision

Version 1.1.0 corrects the sampling time of one dexamethasone-treated chondrocyte sample and regenerates the affected RAIN results, manuscript figures and supplementary tables. The correction changes the dexamethasone rhythmic-gene count from 2,008 to 2,043. Fig. 1B includes WT cartilage, and Fig. 1C shows the 16 genes shared across all four datasets. The eJTK, CircaCompare and continuous analyses assess how gene-list overlap, phase and amplitude depend on the detection method and significance threshold.

[Corrected Dex RAIN, figure replacement checklist and reproducible inputs](revision/README.md)

[Fixed-24-hour eJTK reviewer summary, code, calls and figures](alternative_processing/ejtk/README.md)

[CircaCompare reviewer summary, test-by-test comparison, calls and manuscript figures](alternative_processing/circacompare/README.md)

[Continuous analysis of amplitudes and rhythmicity ranks across all six dataset pairs](alternative_processing/continuous_analysis/README.md)
