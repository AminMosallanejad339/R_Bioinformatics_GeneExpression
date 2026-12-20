# Paired RNA-seq Analysis Pipeline

**An end-to-end RNA-seq analysis workflow for differential expression, functional enrichment, sensitivity analysis, and interactive Shiny visualization of breast cancer tumor versus adjacent normal tissue (GSE103001).**

[![R](https://img.shields.io/badge/R-4.6.2-276DC3)](https://www.r-project.org/)
[![DESeq2](https://img.shields.io/badge/DESeq2-1.54.1-blue)](https://bioconductor.org/packages/DESeq2/)
[![edgeR](https://img.shields.io/badge/edgeR-5.0.0-blue)](https://bioconductor.org/packages/edgeR/)
[![Shiny](https://img.shields.io/badge/Shiny-Interactive-brightgreen)](https://shiny.posit.co/)

> **TL;DR:** 44 samples → 22 paired tumor-normal comparisons → 31,660 filtered genes → **11,530 significant genes (FDR < 0.05)** → 1,660 significant GO Biological Process terms → sensitivity analysis with gene-level Spearman correlation of **0.8594** → 24-stage Shiny pipeline.

---

## Key Results

| Metric                                            |        Result |
| ------------------------------------------------- | ------------: |
| Total samples                                     |            44 |
| Complete patient pairs                            |            22 |
| Genes before filtering                            |        63,677 |
| Genes retained after filtering                    |        31,660 |
| Significant genes (FDR < 0.05)                    |    **11,530** |
| Significant genes (FDR < 0.05 and \|log2FC\| ≥ 1) |     **4,692** |
| Significant GO BP terms                           |     **1,660** |
| GO BP terms tested                                |         5,694 |
| Sensitivity-analysis samples                      | 26 (13 pairs) |
| Sensitivity significant genes (FDR < 0.05)        |         8,315 |
| Gene-level Spearman correlation                   |    **0.8594** |
| Shared significant pathways                       |         1,323 |
| Shared pathways with the same NES direction       | 1,322 / 1,323 |
| Shiny pipeline stages                             |            24 |
| Final validation checks                           |  8 / 8 passed |

---

## Screenshots

> **Note:** The figures below are stored under `docs/figures/`. If a figure is not present in the repository, the corresponding image will not render. See the [Figures](#figures) section for the full list and regeneration instructions.

![Primary Volcano Plot](docs/figures/primary/16_volcano.png)

*Volcano plot for the primary paired differential expression analysis.*

![Primary GSEA Bar Plot](docs/figures/primary/25_gsea_bar.png)

*Selected enriched GO Biological Process terms from the primary GSEA.*

---

## What Makes This Project Different

- **Paired experimental design:** Uses a patient-adjusted model (`~ patient + group`) to account for patient-specific effects.
- **Design-aware filtering:** Uses `edgeR::filterByExpr` rather than arbitrary expression cutoffs.
- **Ranked GSEA:** Uses the full DESeq2 Wald-statistic ranking instead of restricting enrichment analysis to significant genes.
- **Sensitivity analysis:** Repeats the paired analysis using 13 complete QC-OK patient pairs.
- **Interactive Shiny dashboard:** Provides a 24-stage workflow with progress reporting and KPI display.
- **Reproducibility:** Records session information and performs an eight-item final validation checklist.

---

## Data Source

- **Dataset:** [GSE103001](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103001) — NCBI Gene Expression Omnibus (GEO)
- **Organism:** *Homo sapiens*
- **Tissue:** Breast
- **Study population:** ER-positive / HER2-negative breast cancer
- **Experimental design:** 22 paired tumor-normal comparisons
- **Data type:** Raw RNA-seq count data (HTSeq)
- **Total samples:** 44

The expression matrix preserves Ensembl gene identifiers. Ensembl identifiers are mapped to Entrez identifiers for functional enrichment analysis.

---

## Quick Start

### Prerequisites

- R 4.3 or later (the analysis was tested with R 4.6.2).
- Internet access for downloading GEO data and installing packages.
- Docker (optional) for the containerized Shiny dashboard.
- Snakemake (optional) for workflow orchestration.

### 1. Install R dependencies

From the repository root:

```powershell
Rscript scripts/install_packages.R
```

This installs the CRAN and Bioconductor packages required for GEO preparation, DESeq2/edgeR analysis, ranked GSEA, and the Shiny application.

### 2. Download and prepare the actual GSE103001 data

Run:

```powershell
Rscript scripts/prepare_GSE103001.R
```

The preparation script downloads the official supplementary raw-count archive for GSE103001 from NCBI GEO, extracts the 44 sample count files, retrieves the 44 sample annotations through GEOquery, and builds the paired count matrix and metadata.

The prepared files are written to:

```text
data/GSE103001/raw/
data/GSE103001/GSE103001_metadata_raw.csv
data/GSE103001/processed/counts.csv
data/GSE103001/processed/metadata.csv
```

Raw and processed study data are excluded from Git by `.gitignore`; they are downloaded/generated locally.

### 3. Run the dataset-specific analysis

```powershell
Rscript scripts/run_GSE103001.R
```

The primary analysis outputs are written to `outputs/GSE103001_paired_edgeR_GSEA/`. The run requires the prepared count and metadata files and stops if the required inputs are absent or if the 24-stage pipeline does not complete successfully.

### Launch the Shiny dashboard

From the repository root:

```r
shiny::runApp()
```

The Shiny application uses the legacy 24-stage pipeline implemented in `R/pipeline.R` and the small demonstration dataset configured in `config.R`. It is separate from the GSE103001 dataset-specific analysis.

**Data provenance:** `data/counts.csv`, `data/metadata.csv`, and `data/demo/` are demonstration inputs for trying the dashboard; they are not the 44-sample GSE103001 study inputs. Do not use them to reproduce the reported GSE103001 results.
---

## Analysis Workflow

The project includes the following analytical components:

1. Input data validation and metadata checks.
2. Count matrix preparation.
3. Sample-level quality control.
4. Library-size assessment.
5. Expression filtering using `edgeR::filterByExpr`.
6. Normalization and transformed expression analysis.
7. Principal component analysis.
8. Paired differential expression analysis using DESeq2.
9. Differential expression visualization.
10. Ranked Gene Ontology Biological Process GSEA.
11. Export of result tables and figures.
12. Sensitivity analysis using complete QC-OK patient pairs.
13. Comparison of primary and sensitivity results.
14. Final output validation.

The Shiny application organizes its legacy workflow into 24 processing stages.

---

## Primary Differential Expression Analysis

### Statistical design

The primary differential expression analysis used DESeq2 with a paired design:

```r
~ patient + group
```

The comparison was:

```text
Tumor versus Normal
```

The expression filtering stage used `edgeR::filterByExpr` with the study design.

### Primary analysis summary

| Metric                                   | Result |
| ---------------------------------------- | -----: |
| Samples                                  |     44 |
| Complete patient pairs                   |     22 |
| Genes before filtering                   | 63,677 |
| Genes retained after filtering           | 31,660 |
| Genes removed                            | 32,017 |
| Genes with FDR < 0.05                    | 11,530 |
| Genes with FDR < 0.05 and \|log2FC\| ≥ 1 |  4,692 |

The edgeR design-aware filtering step retained 31,660 genes. The previous filtering approach retained 17,093 genes, while the edgeR-based approach retained an additional 14,567 genes.

This comparison describes the difference between filtering strategies; it does not establish that one strategy is universally superior.

### Primary quality control and expression distributions

![Primary library sizes](docs/figures/primary/08_library_size.png)

*Figure 1. Library sizes across primary-analysis samples.*

![Primary density distributions](docs/figures/primary/11a_density.png)

*Figure 2. Sample-level expression density distributions.*

![Primary sample boxplots](docs/figures/primary/11b_boxplot_samples.png)

*Figure 3. Sample-level expression distributions.*

### Primary differential expression results

![Primary log2 fold-change distribution](docs/figures/primary/15_log2fc_hist.png)

*Figure 4. Distribution of estimated log2 fold changes.*

![Primary volcano plot](docs/figures/primary/16_volcano.png)

*Figure 5. Volcano plot for the paired Tumor-versus-Normal comparison.*

![Primary heatmap](docs/figures/primary/18_heatmap.png)

*Figure 6. Heatmap of selected differentially expressed genes.*

![Primary differential expression overview](docs/figures/primary/20_layered.png)

*Figure 7. Integrated differential expression visualization.*

---

## Principal Component Analysis

PCA was performed using variance-stabilizing transformed expression values with `blind = FALSE`.

| Metric                      | Result |
| --------------------------- | -----: |
| PC1 variance explained      |  49.2% |
| PC2 variance explained      |   8.9% |
| Combined variance explained |  58.1% |

The mean PC1 score was -24.12177 for Normal samples and +24.12177 for Tumor samples.

All 22 patient pairs showed a positive Tumor-minus-Normal PC1 shift. The median paired shift was +51.3686.

These results provide a descriptive view of the expression structure. PCA is not an independent inferential test of differential expression, and the observed separation should not be interpreted as proof of statistical significance by itself.

---

## Gene-Level Result: CXCL8

The gene of interest was specified using the Ensembl identifier `ENSG00000169429`, corresponding to CXCL8.

| Metric           |  Primary result |
| ---------------- | --------------: |
| Ensembl ID       | ENSG00000169429 |
| baseMean         |        29.52243 |
| log2 fold change |      -0.1807419 |
| Standard error   |        0.401948 |
| Wald statistic   |       -0.449665 |
| p-value          |        0.652952 |
| Adjusted p-value |       0.7747251 |

CXCL8 was not significantly differentially expressed in the primary analysis at FDR < 0.05.

Its estimated log2 fold change was small, and the adjusted p-value did not provide evidence of a statistically significant difference in this dataset.

---

## Gene Set Enrichment Analysis

### Method

Functional enrichment was performed using ranked Gene Ontology Biological Process GSEA.

The ranking statistic was the DESeq2 Wald statistic. Ensembl identifiers were mapped to Entrez identifiers. Duplicate Entrez mappings were handled deterministically by retaining the entry with the largest absolute ranking statistic.

The analysis used `clusterProfiler::gseGO` with:

- **Ontology:** Biological Process (BP)
- **Minimum gene set size:** 10
- **Maximum gene set size:** 500
- **Multiple-testing correction:** Benjamini-Hochberg
- **Adjusted p-value threshold for reporting:** 0.05

### GSEA summary

| Metric                          | Result |
| ------------------------------- | -----: |
| Input genes                     | 31,660 |
| Unique mapped genes             | 23,156 |
| GO BP terms tested              |  5,694 |
| Significant terms at FDR < 0.05 |  1,660 |
| Unmapped input gene identifiers | 27.53% |
| Tied preranked statistics       |  0.92% |

The unmapped identifier fraction and the presence of one-to-many annotation mappings should be considered when interpreting enrichment results.

### Selected enriched pathways

Positive NES values indicate enrichment toward the Tumor side of the ranked comparison. Negative NES values indicate enrichment toward the Normal side.

| GO Biological Process                         |       NES |      FDR |
| --------------------------------------------- | --------: | -------: |
| Angiogenesis                                  | -2.393729 | 4.56e-25 |
| Blood circulation                             | -2.237198 | 3.03e-19 |
| Muscle system process                         | -2.167060 | 3.92e-16 |
| Response to peptide hormone                   | -2.177009 | 2.36e-15 |
| DNA recombination                             | +2.266865 | 9.92e-15 |
| Chromosome segregation                        | +2.148469 | 2.10e-14 |
| Regulation of anatomical structure size       | -2.097177 | 2.14e-13 |
| Cellular response to peptide hormone stimulus | -2.195525 | 2.68e-13 |
| Nuclear division                              | +2.059034 | 6.83e-13 |
| Cell cycle checkpoint signaling               | +2.414740 | 9.83e-13 |

---

## Sensitivity Analysis

A sensitivity analysis was conducted to evaluate the robustness of the primary findings under a more restrictive sample-selection strategy based on QC-CHECK flags.

Because the original study used a paired design, complete patient pairs were retained. If one sample from a patient pair was excluded, the corresponding paired sample was also excluded.

### Sample selection

| Metric                                   | Primary analysis | Sensitivity analysis |
| ---------------------------------------- | ---------------: | -------------------: |
| Samples                                  |               44 |                   26 |
| Complete patient pairs                   |               22 |                   13 |
| Genes tested                             |           31,660 |               30,674 |
| Genes with FDR < 0.05                    |           11,530 |                8,315 |
| Genes with FDR < 0.05 and \|log2FC\| ≥ 1 |            4,692 |                4,112 |

A total of 18 samples were excluded from the sensitivity analysis:

- 9 QC-CHECK samples.
- 9 corresponding paired samples, excluded to preserve complete patient pairs.

The primary analysis retained all 44 samples. The sensitivity analysis therefore included 13 complete patient pairs (26 samples).

### Sensitivity differential expression

Differential expression was re-evaluated using the same paired DESeq2 model:

```r
~ patient + group
```

The sensitivity analysis tested 30,674 genes. Of these, 8,315 genes were significant at FDR < 0.05, and 4,112 genes met both FDR < 0.05 and an absolute log2 fold-change threshold of at least 1.

![Sensitivity volcano plot](docs/figures/sensitivity/16_volcano.png)

*Figure 8. Sensitivity-analysis volcano plot.*

### Gene-level concordance

A total of 30,157 genes were shared between the primary and sensitivity analyses.

Spearman correlation of log2 fold changes across these shared genes was **0.8594**, indicating strong positive agreement in estimated effect sizes among genes tested in both analyses.

This correlation does not measure agreement across all genes, nor does it imply identical statistical significance in the two analyses.

The results support directional consistency among shared gene-level estimates, while also showing that statistical significance and effect-size estimates can change when sample selection is more restrictive.

---

## Sensitivity GSEA and Pathway Robustness

The sensitivity GSEA identified 5,673 GO Biological Process terms, of which 1,649 were significant at FDR < 0.05. A total of 22,713 unique genes were mapped.

| Metric                         | Primary GSEA | Sensitivity GSEA |
| ------------------------------ | -----------: | ---------------: |
| Unique mapped genes            |       23,156 |           22,713 |
| GO BP terms tested             |        5,694 |            5,673 |
| Significant terms (FDR < 0.05) |        1,660 |            1,649 |

Pathway overlap between the analyses was:

| Comparison metric                                            |  Result |
| ------------------------------------------------------------ | ------: |
| Shared significant pathways                                  |   1,323 |
| Jaccard similarity                                           |   66.6% |
| Shared pathways with the same NES direction                  |   1,322 |
| Same-direction fraction among shared pathways                | 99.924% |
| Primary significant pathways represented in the shared set   |   79.7% |
| Sensitivity significant pathways represented in the shared set |   80.2% |

The Jaccard similarity is the intersection divided by the union of the two significant pathway sets. It is not the percentage of primary pathways retained.

Among the 1,323 shared significant pathways, 1,322 had the same NES direction in both analyses. This indicates strong directional consistency for shared pathways, although the two analyses did not produce identical significant pathway sets.

![Sensitivity GSEA Bar Plot](docs/figures/sensitivity/25_gsea_bar.png)

*Figure 9. Selected enriched GO Biological Process terms from the sensitivity analysis.*

---

## Figures

The README references the following figure files. These files must be present under `docs/figures/` for the images to render on GitHub.

| Figure                                   | Path                                           |
| ---------------------------------------- | ---------------------------------------------- |
| Primary library sizes                    | `docs/figures/primary/08_library_size.png`     |
| Primary density distributions            | `docs/figures/primary/11a_density.png`         |
| Primary sample boxplots                  | `docs/figures/primary/11b_boxplot_samples.png` |
| Primary log2 fold-change distribution    | `docs/figures/primary/15_log2fc_hist.png`      |
| Primary volcano plot                     | `docs/figures/primary/16_volcano.png`          |
| Primary heatmap                          | `docs/figures/primary/18_heatmap.png`          |
| Primary differential expression overview | `docs/figures/primary/20_layered.png`          |
| Primary GSEA bar plot                    | `docs/figures/primary/25_gsea_bar.png`         |
| Sensitivity volcano plot                 | `docs/figures/sensitivity/16_volcano.png`      |
| Sensitivity GSEA bar plot                | `docs/figures/sensitivity/25_gsea_bar.png`     |

To regenerate the figures, run the dataset-specific analysis:

```r
source("scripts/run_GSE103001.R")
```

Figures are written under `outputs/GSE103001_paired_edgeR_GSEA/` and `outputs/GSE103001_sensitivity/`. Copy the required figure files into `docs/figures/primary/` and `docs/figures/sensitivity/` before publishing the repository.

**If a figure is not present in the repository, the corresponding image will not render in the README.** To avoid broken images, either add the required figure files or remove the corresponding image references from the README.

---

## Interpretation and Limitations

The primary analysis identified substantial differential expression between paired breast tumor and adjacent normal tissue samples.

The sensitivity analysis identified fewer significant genes after restricting the dataset to complete QC-OK pairs, while maintaining strong gene-level effect-size concordance among shared genes.

The pathway analysis also showed substantial overlap and high directional agreement among shared significant pathways.

Important limitations include:

- The analysis is based on one public dataset and should not be treated as independent external validation.
- QC-CHECK flags indicate samples requiring review; they are not automatic proof of invalid data.
- The sensitivity analysis includes fewer patient pairs and therefore has a reduced sample size.
- Ensembl-to-Entrez mapping does not cover every input identifier.
- GSEA findings depend on the gene ranking, annotation database, and gene-set definitions.
- PCA is descriptive and is not an independent statistical test.
- Statistical significance does not establish biological causality.
- Potential batch effects were not formally evaluated in the documented analysis.
- Clinical covariates beyond the paired patient and group structure were not formally evaluated in the documented analysis.
- The results should be interpreted in the context of tissue composition, sample characteristics, and the limitations of bulk RNA-seq measurements.

---

## Repository Structure

```text
.
├── R/
│   ├── helpers.R
│   ├── steps.R
│   ├── pipeline.R
│   └── gsea.R
├── scripts/
│   ├── run_GSE103001.R
│   └── config_GSE103001.R
├── data/
│   └── GSE103001/
│       ├── raw/
│       └── processed/
├── docs/
│   └── figures/
│       ├── primary/
│       └── sensitivity/
├── www/
├── app.R
├── config.R
├── DESCRIPTION
├── Dockerfile
└── README.md
```

The repository includes a root-level MIT `LICENSE` file. Its terms apply to this project's software files, not automatically to third-party datasets, GEO records, package dependencies, or external resources.

---

## Outputs

The full analysis generates:

- Quality-control summaries.
- Filtered count matrices.
- Differential expression result tables.
- GSEA result tables.
- Enrichment visualizations.
- Heatmaps and volcano plots.
- Sensitivity-analysis results.
- Session information and validation outputs.

Generated analysis outputs are not necessarily included in the GitHub release. The README figures are stored separately under `docs/figures/`.

---

## Reproducibility and Validation

The recorded primary pipeline run completed all 24 processing stages and passed all 8 final validation checks.

The checks covered:

1. Completion of processing stages.
2. Consistency of sample ordering between the count matrix and metadata.
3. Absence of NA and infinite values in log2CPM.
4. Positive library sizes.
5. Valid p-values.
6. Valid adjusted p-values.
7. Existence of registered figures.
8. Existence of exported tables.

The recorded computational environment was:

- **R:** 4.6.2
- **Operating system:** Windows 11 x64
- **DESeq2:** 1.54.1
- **edgeR:** 5.0.0
- **ggplot2:** 4.0.5
- **Bioconductor:** 3.24

For reproducibility, use the same input data, configuration, package versions, and annotation resources.

---

## Citation

If you use this pipeline in your work, please cite:

> Mosallanejad, A. (2026). *Paired RNA-seq Analysis Pipeline* (v1.0.0) [Computer software]. GitHub.  
> https://github.com/AminMosallanejad339/R_Bioinformatics_GeneExpression

---

## Contributing

Contributions, issues, and feature requests are welcome.

Please open an issue or submit a pull request to discuss proposed changes.

---

## Contact

**Amin Mosallanejad**

GitHub: [AminMosallanejad339](https://github.com/AminMosallanejad339)

---

## License and Data Availability

The project software is distributed under the MIT License as stated in the root-level `LICENSE` file. Third-party datasets and external resources remain subject to their own terms; the project license does not relicense GEO data.

The expression dataset is publicly available through NCBI GEO under accession [GSE103001](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103001).

The dataset remains subject to its own terms of use and the conditions associated with the original study. Any reuse of the GEO data should follow the applicable data-access and attribution requirements.