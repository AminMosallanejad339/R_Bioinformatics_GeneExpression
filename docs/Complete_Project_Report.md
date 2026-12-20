# End-to-End Paired RNA-seq Analysis, Differential Expression, Functional Enrichment, Sensitivity Assessment, and Interactive Shiny Dashboard

**Dataset:** GSE103001
**Analysis type:** Paired RNA-seq transcriptomic analysis
**Organism:** Homo sapiens
**Primary comparison:** Breast Tumor vs. Adjacent Normal Tissue
**Primary samples:** 44
**Complete patient pairs:** 22
**Dashboard pipeline:** 24 processing stages

# Executive Summary

This project implements an end-to-end RNA-seq analysis workflow using the publicly available GEO dataset GSE103001. The study investigates transcriptomic differences between breast tumor and adjacent normal tissue using a paired experimental design.

The project combines reproducible data processing, sample quality control, expression filtering, differential expression analysis, functional enrichment, sensitivity assessment, visualization, and interactive dashboard development.

The primary analysis included 44 samples from 22 patients. After expression filtering using edgeR, 31,660 genes were retained for differential expression analysis using DESeq2.

The paired differential expression model identified 11,530 genes with an adjusted p-value below 0.05. Of these, 4,692 also had an absolute log2 fold change of at least 1.

Functional enrichment was performed using ranked Gene Ontology Biological Process Gene Set Enrichment Analysis (GSEA). A total of 5,694 biological process terms were evaluated, and 1,660 were significant at FDR < 0.05.

A sensitivity analysis was conducted using 13 complete patient pairs selected from samples flagged as QC-OK. This analysis identified 8,315 significant genes and showed strong gene-level concordance with the primary analysis (Spearman correlation = 0.8594).

Pathway-level comparison identified 1,323 shared significant pathways, with 1,322 showing the same normalized enrichment score direction across analyses.

In addition to the computational workflow, the project includes an interactive Shiny dashboard organized into 24 processing stages.

The primary pipeline completed all 24 stages and passed all 8 recorded final validation checks.

# 1. Project Background and Objectives

## 1.1 Background

RNA sequencing (RNA-seq) enables genome-wide investigation of gene expression patterns and molecular differences between biological conditions.

Differential expression analysis can identify genes associated with disease states, while functional enrichment analysis helps interpret these changes at the biological pathway level.

However, reliable RNA-seq analysis requires more than statistical testing. It also requires:

- Careful data acquisition.
- Correct sample annotation.
- Appropriate experimental design.
- Quality-control assessment.
- Expression filtering.
- Statistical modeling.
- Multiple-testing correction.
- Functional interpretation.
- Robustness assessment.
- Reproducible computational implementation.

This project was designed to integrate these components into a modular and reusable R workflow.

## 1.2 Main Objectives

The main objectives were:

1. Acquire and process public RNA-seq count data.
2. Construct a validated expression matrix and sample metadata.
3. Implement a paired differential expression model.
4. Evaluate sample and sequencing quality.
5. Apply design-aware expression filtering.
6. Identify differentially expressed genes.
7. Perform ranked functional enrichment analysis.
8. Investigate a predefined gene of interest, CXCL8.
9. Assess robustness through sensitivity analysis.
10. Compare gene-level and pathway-level findings.
11. Develop an interactive Shiny dashboard.
12. Prepare a reproducible GitHub release.

# 2. Dataset Acquisition

## 2.1 Dataset Information

The project uses the public GEO dataset:

**GSE103001**

NCBI GEO record:

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103001

The dataset contains breast cancer tumor samples and adjacent normal tissue samples.

The study population consists of ER-positive / HER2-negative breast cancer samples.

## 2.2 Raw Data Acquisition

The raw count files were obtained from the GEO supplementary data archive.

The downloaded archive was:

```
GSE103001_RAW.tar
```

The archive contained 44 compressed text count files.

Each file contained:

- 63,682 rows.
- Two columns.
- 63,677 Ensembl gene entries.
- Five HTSeq summary entries.

The five HTSeq summary rows were excluded from the biological gene expression matrix.

## 2.3 Study Design

The study contains paired tumor and normal samples from 22 patients.

| Characteristic | Value |
| -------------- | ----- |
| Total samples  | 44    |
| Patients       | 22    |
| Tumor samples  | 22    |
| Normal samples | 22    |
| Complete pairs | 22    |

The paired structure is important because samples from the same patient may share biological characteristics unrelated to tumor status.

Accounting for patient-specific effects improves the statistical design.

# 3. Data Preprocessing and Metadata Construction

## 3.1 Count Matrix Construction

The individual count files were processed and combined into a unified expression matrix.

The processed data included:

- `counts.csv`
- `counts_matrix.rds`
- `metadata.csv`
- `metadata.rds`
- `config_real.rds`

The expression matrix preserved Ensembl gene identifiers.

## 3.2 Metadata Structure

The sample metadata included the following columns:

| Column        | Description           |
| ------------- | --------------------- |
| sample_id     | Sample identifier     |
| patient       | Patient identifier    |
| group         | Tumor or Normal       |
| title         | Original sample title |
| geo_accession | GEO accession         |

## 3.3 Analysis Configuration

The dataset-specific configuration specified:

| Parameter                      | Value           |
| ------------------------------ | --------------- |
| Sample column                  | sample_id       |
| Group column                   | group           |
| Patient column                 | patient         |
| Control level                  | Normal          |
| Case level                     | Tumor           |
| Differential expression method | DESeq2          |
| Gene of interest               | ENSG00000169429 |

The gene of interest corresponds to CXCL8.

## 3.4 Data Validation

The workflow included checks to ensure:

- Sample identifiers were correctly represented.
- Metadata and expression matrix sample order matched.
- Count values were available for the intended samples.
- The paired experimental structure was preserved.
- Configuration parameters were consistent with the dataset.

# 4. Software Architecture

## 4.1 Modular R Structure

The project was organized into reusable R modules.

The main structure included:

```
R/
├── helpers.R
├── steps.R
├── pipeline.R
└── gsea.R

scripts/
├── run_GSE103001.R
└── config_GSE103001.R

data/
└── GSE103001/
    ├── raw/
    └── processed/

outputs/
├── GSE103001_paired_edgeR_GSEA/
└── GSE103001_sensitivity/

app.R
config.R
DESCRIPTION
Dockerfile
README.md
```

## 4.2 Main Components

### helpers.R

Contains reusable helper functions for data handling, validation, and common processing operations.

### steps.R

Contains the processing-stage implementation used by the analytical workflow.

### pipeline.R

Implements the legacy Shiny pipeline and its execution logic.

### gsea.R

Contains functional enrichment analysis functionality.

### run_GSE103001.R

Provides the standalone dataset-specific analysis entry point.

### config_GSE103001.R

Defines dataset-specific analysis settings.

### app.R

Implements the interactive Shiny dashboard.

## 4.3 Design Principles

The software architecture emphasizes:

- Modular implementation.
- Separation of configuration and analysis logic.
- Reusable functions.
- Reproducible execution.
- Structured output generation.
- Validation of intermediate and final results.

# 5. Sample Quality Control

## 5.1 QC Objectives

Quality control was performed to evaluate sample-level expression characteristics and identify samples requiring additional review.

The workflow included library-size evaluation and expression distribution assessment.

QC was used to characterize sample quality rather than automatically exclude samples from the primary analysis.

## 5.2 Primary QC Results

The recorded QC classification was:

| QC classification | Samples |
| ----------------- | ------- |
| QC-OK             | 35      |
| QC-CHECK          | 9       |
| Total             | 44      |

QC-CHECK indicates that a sample requires additional review.

It does not necessarily mean that the sample is biologically invalid or must be excluded from all analyses.

## 5.3 QC Visualizations

The primary analysis generated:

- Library-size plot.
- Density distributions.
- Sample boxplots.

These visualizations were used to inspect sequencing depth and sample-level expression distributions.

# 6. Gene Expression Filtering

## 6.1 Filtering Strategy

Gene expression filtering was implemented using:

```
edgeR::filterByExpr
```

The filtering procedure used the experimental design to determine whether genes had sufficient expression for downstream statistical analysis.

This is a design-aware filtering strategy.

## 6.2 Filtering Results

| Metric                 | Result |
| ---------------------- | ------ |
| Genes before filtering | 63,677 |
| Genes retained         | 31,660 |
| Genes removed          | 32,017 |

## 6.3 Comparison with Previous Filtering

The previous filtering approach retained 17,093 genes.

The edgeR-based approach retained:

- 31,660 genes in total.
- 17,093 genes shared with the previous approach.
- 14,567 additional genes.

This demonstrates that the filtering strategies produced different retained gene sets.

The comparison should not be interpreted as evidence that one filtering method is universally superior.

# 7. Expression Transformation and Principal Component Analysis

## 7.1 Variance-Stabilizing Transformation

Variance-stabilizing transformation was performed using DESeq2.

The transformation was used for exploratory expression analysis and PCA.

## 7.2 PCA Results

| Metric                      | Result |
| --------------------------- | ------ |
| PC1 variance explained      | 49.2%  |
| PC2 variance explained      | 8.9%   |
| Combined variance explained | 58.1%  |

The mean PC1 scores were:

| Group  | Mean PC1  |
| ------ | --------- |
| Normal | -24.12177 |
| Tumor  | +24.12177 |

All 22 patient pairs showed a positive Tumor-minus-Normal PC1 shift.

The median paired shift was:

```
+51.3686
```

## 7.3 Interpretation

The PCA results indicate a consistent descriptive difference between tumor and normal samples along the first principal component.

However, PCA is an exploratory technique and does not replace formal differential expression testing.

The numerical PCA results are documented here. A PCA image is not included because it was not present in the recorded figure export list.

# 8. Primary Differential Expression Analysis

## 8.1 Statistical Model

Differential expression analysis was performed using DESeq2.

The paired design was:

```
~ patient + group
```

The tested contrast was:

```
Tumor versus Normal
```

The patient factor accounts for patient-specific variation.

## 8.2 Primary Analysis Results

| Metric                                | Result |
| ------------------------------------- | ------ |
| Samples                               | 44     |
| Complete patient pairs                | 22     |
| Genes tested                          | 31,660 |
| Significant genes, FDR < 0.05         | 11,530 |
| Significant genes with \|log2FC\| ≥ 1 | 4,692  |

The results were based on DESeq2 Wald statistics and Benjamini-Hochberg adjusted p-values.

## 8.3 Statistical Interpretation

A total of 11,530 genes met the adjusted p-value threshold.

A more restrictive threshold combining statistical significance and effect size identified 4,692 genes.

The two thresholds serve different purposes:

- FDR < 0.05 identifies genes with statistically significant adjusted p-values.
- FDR < 0.05 and absolute log2FC ≥ 1 additionally requires a larger estimated effect size.

## 8.4 Differential Expression Visualizations

The primary analysis generated:

1. Log2 fold-change distribution.
2. Volcano plot.
3. Differential expression heatmap.
4. Integrated differential expression visualization.

These figures provide complementary views of the differential expression results.

# 9. Gene of Interest: CXCL8

## 9.1 Gene Identification

The predefined gene of interest was:

```
ENSG00000169429
```

This Ensembl identifier corresponds to CXCL8.

## 9.2 Primary Differential Expression Result

| Metric           | Result          |
| ---------------- | --------------- |
| Ensembl ID       | ENSG00000169429 |
| baseMean         | 29.52243        |
| log2FC           | -0.1807419      |
| lfcSE            | 0.401948        |
| Wald statistic   | -0.449665       |
| p-value          | 0.652952        |
| Adjusted p-value | 0.7747251       |

## 9.3 Interpretation

CXCL8 did not reach statistical significance in the primary differential expression analysis.

Its adjusted p-value was 0.7747251, which is substantially above the FDR threshold of 0.05.

The estimated log2 fold change was also relatively small.

Therefore, the primary analysis did not provide statistically significant evidence of differential CXCL8 expression in this dataset.

# 10. Gene Set Enrichment Analysis

## 10.1 Methodological Improvement

The original enrichment approach was replaced with a ranked GSEA implementation.

The final approach uses the full ranked gene list rather than only a subset of significant genes.

The ranking statistic was the DESeq2 Wald statistic.

## 10.2 Identifier Mapping

Ensembl identifiers were mapped to Entrez identifiers.

The workflow:

1. Removed Ensembl version suffixes where present.
2. Mapped gene identifiers to Entrez identifiers.
3. Resolved duplicate Entrez mappings deterministically.
4. Retained the entry with the largest absolute ranking statistic.
5. Constructed a ranked gene vector.

## 10.3 GSEA Implementation

The analysis used:

```
clusterProfiler::gseGO
```

The settings included:

| Parameter                   | Value    |
| --------------------------- | -------- |
| Ontology                    | BP       |
| Key type                    | ENTREZID |
| Minimum gene set size       | 10       |
| Maximum gene set size       | 500      |
| Multiple-testing correction | BH       |
| p-value cutoff              | 1        |
| Random seed                 | Enabled  |
| Numerical epsilon           | 0        |

## 10.4 Primary GSEA Results

| Metric                  | Result |
| ----------------------- | ------ |
| Input genes             | 31,660 |
| Unique mapped genes     | 23,156 |
| GO BP terms             | 5,694  |
| Significant GO BP terms | 1,660  |
| Unmapped identifiers    | 27.53% |
| Tied ranking statistics | 0.92%  |

## 10.5 Selected Pathways

Positive NES values indicate enrichment toward the Tumor side, while negative NES values indicate enrichment toward the Normal side.

| Biological Process                            | NES       | FDR      |
| --------------------------------------------- | --------- | -------- |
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

## 10.6 Interpretation

The enrichment results indicate differences in several biological processes between the tumor and normal conditions.

The selected pathways include processes related to:

- Angiogenesis.
- Blood circulation.
- Muscle system organization.
- Peptide hormone response.
- DNA recombination.
- Chromosome segregation.
- Nuclear division.
- Cell-cycle checkpoint signaling.

These findings are statistical enrichment results and should be interpreted in the context of the study design, gene annotation coverage, and biological limitations.

# 11. Sensitivity Analysis

## 11.1 Purpose

A sensitivity analysis was performed to assess whether the primary findings were robust to a more restrictive sample-selection strategy.

The sensitivity analysis excluded samples flagged as QC-CHECK.

Because the original study used paired samples, the corresponding partner sample was also excluded whenever one sample from a patient pair was removed.

## 11.2 Sample Selection

| Metric                                | Primary | Sensitivity |
| ------------------------------------- | ------- | ----------- |
| Samples                               | 44      | 26          |
| Complete pairs                        | 22      | 13          |
| Genes tested                          | 31,660  | 30,674      |
| Significant genes, FDR < 0.05         | 11,530  | 8,315       |
| Significant genes with \|log2FC\| ≥ 1 | 4,692   | 4,112       |

A total of 18 samples were excluded:

- 9 QC-CHECK samples.
- 9 corresponding paired samples.

The sensitivity analysis retained 13 complete patient pairs.

## 11.3 Sensitivity Quality Control

The sensitivity analysis was restricted to samples classified as QC-OK.

The paired structure was maintained throughout the analysis.

The QC-CHECK designation was used as a selection criterion for robustness assessment. It does not independently establish that a sample is invalid.

## 11.4 Sensitivity Differential Expression

The same paired DESeq2 design was applied:

```
~ patient + group
```

The sensitivity analysis tested 30,674 genes.

The results were:

- 8,315 genes with FDR < 0.05.
- 4,112 genes with FDR < 0.05 and absolute log2FC ≥ 1.

The number of significant genes was lower than in the primary analysis.

This is consistent with the reduced sample size and the more restrictive selection criteria, although the exact contribution of each factor cannot be determined from these summary statistics alone.

## 11.5 Gene-Level Concordance

A total of 30,157 genes were shared between the primary and sensitivity differential expression results.

The Spearman correlation between their log2 fold changes was:

**0.8594198**

This indicates strong positive agreement between the estimated gene-level effect sizes.

The result supports directional consistency across the two analyses, although it does not imply identical statistical significance or identical effect sizes.

# 12. Sensitivity GSEA and Pathway Robustness

## 12.1 Sensitivity GSEA Results

| Metric                        | Primary | Sensitivity |
| ----------------------------- | ------- | ----------- |
| Unique mapped genes           | 23,156  | 22,713      |
| GO BP terms                   | 5,694   | 5,673       |
| Significant terms, FDR < 0.05 | 1,660   | 1,649       |

The sensitivity GSEA identified 1,649 significant biological process terms.

## 12.2 Pathway Overlap

The pathway comparison identified:

| Metric                                      | Result  |
| ------------------------------------------- | ------- |
| Primary significant pathways                | 1,660   |
| Sensitivity significant pathways            | 1,649   |
| Shared significant pathways                 | 1,323   |
| Jaccard similarity                          | 66.6%   |
| Shared pathways with the same NES direction | 1,322   |
| Same-direction fraction                     | 99.924% |

The Jaccard similarity is calculated as:

```
Intersection / Union
```

Therefore, 66.6% represents the similarity of the two significant pathway sets relative to their union. It does not represent the percentage of primary pathways retained.

The shared pathway fractions were:

- 79.7% of the primary significant pathways.
- 80.2% of the sensitivity significant pathways.

Among the 1,323 shared pathways, 1,322 showed the same NES direction.

## 12.3 Interpretation

The pathway-level results show strong directional agreement between the primary and sensitivity analyses.

However, the two analyses did not identify identical significant pathway sets.

The results support robustness of many pathway-level signals under the alternative sample-selection strategy, but they do not establish that all findings are invariant to sample selection.

# 13. Visualization and Reporting

The project generated figures for both the primary and sensitivity analyses.

The exported figure categories included:

| Figure           | Purpose                                          |
| ---------------- | ------------------------------------------------ |
| Library size     | Sequencing depth assessment                      |
| Density plot     | Expression distribution assessment               |
| Sample boxplots  | Sample-level expression comparison               |
| Log2FC histogram | Effect-size distribution                         |
| Volcano plot     | Statistical significance and effect size         |
| Heatmap          | Expression patterns of selected genes            |
| Layered overview | Integrated differential expression visualization |
| GSEA bar plot    | Enriched biological processes                    |

Eight primary figures and eight sensitivity figures were included in the planned GitHub release structure.

PCA numerical results were recorded, but a PCA image was not present in the verified figure export list.

# 14. Interactive Shiny Dashboard

## 14.1 Dashboard Objectives

The project includes an interactive Shiny dashboard designed to provide an accessible interface to the analytical workflow.

The dashboard is intended to support:

- Execution of analysis stages.
- Progress monitoring.
- Structured processing.
- Visualization of analytical results.
- Reusable workflow execution.

## 14.2 Pipeline Architecture

The legacy Shiny pipeline is implemented through:

```
R/pipeline.R
```

The main execution function is:

```
run_pipeline(c2, progress = ...)
```

The pipeline contains 24 processing stages:

`step01` through `step24`.

## 14.3 Processing Stages

The dashboard pipeline is organized into 24 sequential stages.

The implementation separates processing logic into individual steps rather than placing all analysis operations into a single monolithic function.

The exact stage-level implementation is defined in `R/steps.R` and the associated pipeline modules.

The dashboard also uses UTF-8-aware source loading to support the project's source files.

## 14.4 User Interface

The Shiny interface includes a customized visual design and CSS styling.

The stylesheet is located at:

```
www/cinematic.css
```

The dashboard is designed to provide a more accessible presentation of the computational workflow.

## 14.5 Important Architecture Distinction

The dashboard's 24-stage legacy pipeline and the dataset-specific standalone analysis script are related project components, but they should not be treated as identical execution paths without verifying their individual implementations.

The dataset-specific script is:

```
scripts/run_GSE103001.R
```

The dashboard pipeline entry point is:

```
run_pipeline(c2, progress = ...)
```

# 15. Pipeline Validation

## 15.1 Primary Pipeline Execution

The recorded primary pipeline execution completed all 24 processing stages.

No failed processing stage was reported.

GSEA completed successfully.

## 15.2 Final Validation Checks

All eight recorded final validation checks passed.

| Check                       | Result |
| --------------------------- | ------ |
| Processing stages completed | PASS   |
| Sample order consistency    | PASS   |
| No NA/Inf in log2CPM        | PASS   |
| Positive library sizes      | PASS   |
| Valid p-values              | PASS   |
| Valid adjusted p-values     | PASS   |
| Registered figures exist    | PASS   |
| Exported tables exist       | PASS   |

## 15.3 Additional Recorded Results

| Metric                | Result      |
| --------------------- | ----------- |
| Failed stage          | None        |
| GSEA mapped genes     | 23,156      |
| GO terms tested       | 5,694       |
| DE result dimensions  | 31,660 × 11 |
| Significant DE genes  | 11,530      |
| Exported output files | 24          |

DESeq2 independent filtering resulted in some NA adjusted p-values. The final validation handled these NA values appropriately and validated the available adjusted p-values.

# 16. Computational Environment

The recorded computational environment was:

| Component        | Version / Environment |
| ---------------- | --------------------- |
| Operating system | Windows 11 x64        |
| R                | 4.6.2                 |
| DESeq2           | 1.54.1                |
| edgeR            | 5.0.0                 |
| ggplot2          | 4.0.5                 |
| Bioconductor     | 3.24                  |

The exact session information was recorded in:

```
session_info.txt
```

The project also includes a package description and Dockerfile.

The presence of a Dockerfile does not, by itself, establish that a complete container build and execution test has been performed.

# 17. GitHub Release Preparation

## 17.1 Release Structure

A dedicated release directory was created:

```
GitHub_Release/
```

The release preparation included:

- R source modules.
- Dataset-specific scripts.
- Configuration files.
- Shiny application files.
- Documentation.
- CSS assets.
- Package metadata.
- Dockerfile.
- README.

## 17.2 Excluded Content

The release preparation excluded selected development and generated content, including:

- `.git`
- `renv`
- `node_modules`
- Large generated output directories
- Binary files

The release directory was recorded as containing approximately 124 files and approximately 20.83 MB at the time of the last inspection.

## 17.3 Path Portability

The release files were checked for absolute local paths in R, Markdown, and text files.

No `setwd(` calls were found in the inspected source files.

These checks support portability, although a complete clean-environment execution test was not recorded.

## 17.4 Documentation

The project documentation includes:

- Main README.
- Technical analysis report.
- Scientific report.
- Sensitivity analysis report.
- Figure assets.

The final figure references use relative repository paths under:

```
docs/figures/primary/
```

and

```
docs/figures/sensitivity/
```

The presence of all referenced images in the final committed repository must be verified before publication.

# 18. Scientific Interpretation

The primary paired differential expression analysis identified a substantial number of statistically significant genes.

The sensitivity analysis, based on a more restrictive set of complete patient pairs, identified fewer significant genes but maintained strong correlation in gene-level effect estimates.

The functional enrichment analysis identified numerous biological processes associated with the ranked differential expression results.

The pathway comparison showed substantial overlap and very high directional agreement among shared significant pathways.

These results demonstrate the value of combining:

- Paired statistical modeling.
- Design-aware expression filtering.
- Ranked functional enrichment.
- Sample-level QC.
- Sensitivity analysis.
- Reproducible computational implementation.

Nevertheless, the findings should be interpreted as dataset-specific statistical evidence rather than as proof of biological causality.

# 19. Limitations

The following limitations should be considered.

## 19.1 Single Dataset

The analysis uses one public dataset. Independent external validation is required before generalizing the findings.

## 19.2 Sample Size

The primary analysis includes 22 patient pairs. The sensitivity analysis includes only 13 complete patient pairs.

## 19.3 Quality-Control Selection

QC-CHECK is a review flag, not proof of biological invalidity.

The sensitivity analysis evaluates robustness to a specific sample-selection strategy and does not establish that excluded samples were erroneous.

## 19.4 Identifier Mapping

Not all Ensembl identifiers were mapped to Entrez identifiers.

The primary GSEA mapped 23,156 unique genes from 31,660 input genes.

## 19.5 Annotation Dependence

GSEA results depend on the annotation database, gene-set definitions, ranking metric, and identifier mapping.

## 19.6 PCA Interpretation

PCA is exploratory and descriptive. It is not an independent statistical test of differential expression.

## 19.7 Reproducibility

A successful recorded pipeline run does not automatically guarantee identical execution across different operating systems or package versions.

The computational environment and data configuration should be preserved for future reproduction.

# 20. Future Development

Potential future improvements include:

1. External validation using independent breast cancer RNA-seq datasets.
2. Updated gene annotation and mapping reports.
3. Additional pathway databases such as KEGG and Reactome.
4. More extensive gene-level sensitivity comparisons.
5. Automated reporting of sample-level QC metrics.
6. Containerized clean-environment execution testing.
7. Continuous integration for code and pipeline validation.
8. Automated GitHub release checks.
9. Enhanced dashboard reporting and downloadable results.
10. Integration of additional molecular datasets where scientifically justified.

These are proposed future directions and are not claimed as completed project components.

# 21. Conclusion

This project established an end-to-end paired RNA-seq analysis workflow using the GSE103001 breast cancer dataset.

The workflow integrated raw count preparation, metadata construction, quality control, design-aware filtering, paired DESeq2 analysis, ranked GSEA, sensitivity analysis, visualization, and interactive Shiny dashboard development.

The primary analysis included 44 samples from 22 patients and tested 31,660 genes. It identified 11,530 genes with FDR < 0.05.

The sensitivity analysis included 26 samples from 13 complete patient pairs and identified 8,315 significant genes.

Gene-level effect estimates showed a Spearman correlation of 0.8594 between the two analyses.

At the pathway level, 1,323 significant pathways were shared, and 1,322 showed the same NES direction.

The Shiny dashboard provides a structured interface to a 24-stage legacy processing pipeline. The recorded primary pipeline execution completed all 24 stages and passed all eight final validation checks.

Overall, the project demonstrates an integrated approach to reproducible bioinformatics analysis, statistical modeling, functional interpretation, robustness assessment, and interactive scientific software development.



# 22. Critical Statistical and Methodological Considerations

## 22.1 Differential Expression Reporting

The primary DESeq2 analysis evaluated 31,660 filtered genes using a paired design:

```
~ patient + group
```

The Tumor-versus-Normal contrast identified 11,530 genes with adjusted p-values below 0.05. Of these, 4,692 also satisfied an absolute log2 fold-change threshold of at least 1.

DESeq2 independent filtering resulted in 3,069 genes with NA adjusted p-values in the exported result table.

These NA values should not be interpreted as genes with non-significant adjusted p-values. They represent genes for which an adjusted p-value was not reported by the independent-filtering procedure.

Consequently, the distinction between the total number of tested genes and the number with valid adjusted p-values must be maintained.

The following additional descriptive statistics remain to be extracted from the complete DESeq2 result table:

- Number of significantly upregulated genes.
- Number of significantly downregulated genes.
- Median log2 fold change.
- Interquartile range of log2 fold change.
- Distribution of positive and negative effect estimates.

These statistics should be calculated from the exported DESeq2 results rather than inferred from the total number of significant genes.

## 22.2 Gene-Level Concordance and Shared Gene Sets

The primary analysis tested 31,660 genes, whereas the sensitivity analysis tested 30,674 genes.

The two result sets shared 30,157 genes.

The resulting set differences are:

| Gene set                  | Number |
| ------------------------- | ------ |
| Primary analysis only     | 1,503  |
| Sensitivity analysis only | 517    |
| Shared genes              | 30,157 |
| Primary genes             | 31,660 |
| Sensitivity genes         | 30,674 |

The differences are consistent with the use of separate expression filtering procedures or retained gene sets in the primary and sensitivity analyses.

However, the exact reasons for individual gene exclusions should be established by comparing the retained-gene lists and filtering outputs from both analyses.

The Spearman correlation of 0.8594198 was calculated using the 30,157 genes shared between the two result sets.

This correlation therefore describes agreement among genes present in both analyses. It does not evaluate genes that were retained in only one analysis.

The shared-gene restriction may introduce selection effects because inclusion depends on expression filtering and the analysis-specific retained gene sets. Accordingly, the correlation should not be interpreted as evidence that all genes or all biological signals are equally robust.

A more complete assessment would additionally compare:

1. Genes retained in both analyses.
2. Genes retained only in the primary analysis.
3. Genes retained only in the sensitivity analysis.
4. The distribution of effect sizes across these groups.

## 22.3 Pathway Overlap and Asymmetry

The primary GSEA identified 1,660 significant GO Biological Process terms, while the sensitivity GSEA identified 1,649.

The two analyses shared 1,323 significant pathways.

| Pathway comparison               | Number |
| -------------------------------- | ------ |
| Primary significant pathways     | 1,660  |
| Sensitivity significant pathways | 1,649  |
| Shared pathways                  | 1,323  |
| Primary-only pathways            | 337    |
| Sensitivity-only pathways        | 326    |

The Jaccard similarity was 66.6%.

The shared pathways represented:

- 79.7% of the primary significant pathway set.
- 80.2% of the sensitivity significant pathway set.

Among the 1,323 shared pathways, 1,322 showed the same NES direction.

This indicates strong directional agreement among shared significant pathways.

However, the 337 primary-only pathways and 326 sensitivity-only pathways demonstrate that the two analyses did not produce identical enrichment results.

The pathway differences may reflect changes in sample composition, statistical power, gene filtering, and the ranked gene lists used for enrichment analysis.

The current summary statistics do not identify the relative contribution of each factor.

The Jaccard similarity and the retained fractions describe different aspects of pathway overlap and should not be used interchangeably.

## 22.4 GSEA Reporting Limitations

The primary GSEA report currently summarizes normalized enrichment scores and adjusted p-values for selected pathways.

A complete pathway-level interpretation should also report:

- Gene set size.
- Enrichment score.
- Normalized enrichment score.
- Nominal p-value.
- Adjusted p-value.
- Leading-edge gene count.
- Leading-edge genes.
- Core enrichment genes.

These fields should be extracted from the complete `gseGO` result object.

The selected pathway table in the current report is therefore a summary rather than a complete pathway-level statistical report.

No gene-set size or leading-edge values should be inferred from NES or FDR alone.

# 23. Study Design and Sample Selection Considerations

## 23.1 QC-CHECK Classification

The primary QC assessment classified 35 samples as QC-OK and 9 samples as QC-CHECK.

| QC classification | Samples | Percentage |
| ----------------- | ------- | ---------- |
| QC-OK             | 35      | 79.5%      |
| QC-CHECK          | 9       | 20.5%      |
| Total             | 44      | 100%       |

The QC-CHECK fraction is approximately 20.5%.

This proportion warrants transparent reporting and further examination.

However, the exact thresholds responsible for each QC-CHECK classification must be documented from the QC implementation.

The current project summary does not provide verified numerical thresholds for library size, density distribution, or other QC metrics.

Therefore, the QC-CHECK classification should be described as a review flag rather than a validated sample-exclusion criterion.

A complete QC methods report should include:

- The exact library-size assessment criteria.
- Any numerical thresholds used.
- The expression-distribution criteria.
- The method used to assign QC-OK or QC-CHECK.
- Sample-level reasons for each flag.

These criteria should be extracted from the implemented QC code and sample-level QC outputs.

## 23.2 Paired Sample Exclusion

The sensitivity analysis retained 13 complete patient pairs, corresponding to 26 samples.

The recorded exclusion consisted of:

- 9 QC-CHECK samples.
- 9 corresponding partner samples.

A total of 18 samples were therefore excluded.

The resulting sample count is consistent with the reported sensitivity analysis:

44 - 18 = 26 samples.

The complete-pair requirement means that both samples from each retained patient were included.

The sample-level exclusion table should be retained as supporting evidence to verify that each excluded sample and its corresponding patient partner were handled correctly.

The number of patients with both samples flagged QC-CHECK, if any, should be verified from the original metadata and QC classification table rather than assumed.

## 23.3 Batch Effects

The current analysis summary does not establish whether batch effects were present or absent.

No conclusion about the absence of batch effects should therefore be made.

A formal batch assessment would require checking whether the GEO metadata contains relevant processing variables, such as:

- Sequencing batch.
- Library preparation batch.
- Sequencing run.
- Processing date.
- Technical replicate information.

If a suitable batch variable is available, its relationship with the expression data and study groups should be evaluated.

If batch information is unavailable, this should be reported as a limitation.

A batch term should not be added to the differential expression model without confirming that the corresponding variable exists and that the experimental design supports its estimation.

## 23.4 Potential Clinical Confounding

The study population is described as ER-positive / HER2-negative.

However, the available project summary does not establish whether age, tumor stage, treatment history, or other clinical variables were available in the processed metadata.

The current model includes patient and group:

```
~ patient + group
```

It does not explicitly include additional clinical covariates.

Therefore, the current analysis should not be described as adjusted for age, tumor stage, treatment history, or other clinical variables.

The availability and completeness of these variables should be assessed before considering additional covariate-adjusted models.

# 24. Reproducibility and Software Engineering Limitations

## 24.1 Clean-Environment Validation

The primary pipeline completed all 24 processing stages and passed all 8 recorded final validation checks.

However, this does not establish that the project has been executed successfully in a completely clean environment.

The following distinction is important:

- Recorded successful execution: confirmed.
- Clean-environment reproducibility test: not yet documented.

A clean-environment test should begin with a fresh R installation or isolated environment and should verify dependency installation, input availability, complete pipeline execution, and output generation.

## 24.2 Docker Validation

The repository includes a Dockerfile.

The existence of a Dockerfile demonstrates that a container build specification has been provided.

It does not establish that the image has been successfully built or that the analysis has been executed inside the container.

Until a successful build and execution are recorded, Docker reproducibility should be described as prepared but not validated.

## 24.3 Continuous Integration

Automated continuous integration has not been documented as a completed project feature.

GitHub Actions or another CI system could be added to automate:

- R syntax checks.
- Dependency validation.
- Unit tests.
- Input structure checks.
- Pipeline smoke tests.
- Output validation.

These remain future development tasks unless an actual workflow has been implemented and executed.

## 24.4 R and Bioconductor Versions

The recorded computational environment reports:

| Component    | Recorded version |
| ------------ | ---------------- |
| R            | 4.6.2            |
| Bioconductor | 3.24             |
| DESeq2       | 1.54.1           |
| edgeR        | 5.0.0            |
| ggplot2      | 4.0.5            |

The recorded R session date is 2026-10-29.

These version values should be retained as recorded environment information, but they should be independently checked against the actual `sessionInfo()` output and package installation records before publication.

A version number should not be changed solely because it appears unusually recent.

## 24.5 Release Validation

The GitHub release directory was recorded as containing approximately 124 files and approximately 20.83 MB at the time of inspection.

The release preparation excluded selected generated outputs, development folders, and binary files.

Absolute local paths and `setwd()` usage were checked in the inspected source and documentation files.

These checks support portability but do not replace a clean clone-and-run test.

# 25. Biological Interpretation and Additional Validation

## 25.1 CXCL8

CXCL8, also known as interleukin-8 (IL-8), was selected as the predefined gene of interest.

The primary analysis reported:

| Metric           | Result          |
| ---------------- | --------------- |
| Ensembl ID       | ENSG00000169429 |
| baseMean         | 29.52243        |
| log2FC           | -0.1807419      |
| p-value          | 0.652952        |
| Adjusted p-value | 0.7747251       |

The estimated effect was small and did not reach statistical significance.

Although CXCL8 has been implicated in inflammatory signaling and cancer-related processes, its expression can vary across breast cancer subtypes, tumor microenvironments, cohorts, and experimental platforms.

The present result should therefore be interpreted as a dataset-specific observation.

It does not establish that CXCL8 is generally downregulated in ER-positive / HER2-negative breast cancer.

The sensitivity-analysis result for CXCL8 has not been included in the currently available numerical summary and must be extracted from the sensitivity DESeq2 result table before making a claim about its robustness.

## 25.2 Breast Cancer Marker Validation

The current report does not include a systematic validation of established breast cancer-associated genes.

A supplementary marker assessment could include:

- ESR1.
- PGR.
- ERBB2.
- MKI67.
- EPCAM.
- KRT8.
- KRT18.
- FOXA1.

These genes should be examined using their verified identifiers and the actual normalized expression and differential expression results.

Their inclusion should be considered an exploratory biological consistency assessment rather than a replacement for the primary statistical analysis.

No expected expression direction should be presented as an observed project result until the corresponding gene-level values have been extracted.

## 25.3 Interpretation of Angiogenesis Enrichment

Angiogenesis was among the strongest enriched pathways in the primary GSEA results:

| Metric  | Result       |
| ------- | ------------ |
| Pathway | Angiogenesis |
| NES     | -2.393729    |
| FDR     | 4.56e-25     |

Under the Tumor-versus-Normal ranking convention used in this analysis, the negative NES indicates enrichment toward the Normal side of the ranked gene list.

This result may appear unexpected because angiogenesis is commonly associated with tumor progression.

However, pathway enrichment does not directly measure the total level of angiogenesis in a tissue.

Possible explanations include:

- Differences in tissue composition.
- Contributions from stromal and vascular cells.
- Differences in the specific genes represented in the pathway.
- The paired study population and molecular subtype.
- Gene annotation and pathway-definition effects.
- Relative rather than absolute expression changes.

The current results do not identify which explanation is responsible.

A more complete interpretation requires inspection of the leading-edge genes and their individual fold changes.

The negative NES should therefore be reported accurately without claiming that tumor tissue has globally reduced angiogenesis.

# 26. Overall Assessment

The project provides a substantial computational RNA-seq workflow with a paired statistical design, functional enrichment, sensitivity assessment, visualization, and a 24-stage Shiny pipeline.

The primary and sensitivity analyses show strong agreement in gene-level effect estimates and in the direction of shared enriched pathways.

Nevertheless, several additional analyses would strengthen the scientific interpretation and reproducibility:

1. Exporting complete DESeq2 descriptive statistics.
2. Reporting upregulated and downregulated gene counts separately.
3. Documenting independent-filtering NA values.
4. Extracting GSEA gene-set sizes and leading-edge genes.
5. Comparing retained gene lists directly.
6. Documenting the exact QC classification rules.
7. Evaluating available batch and clinical metadata.
8. Testing the sensitivity result for CXCL8.
9. Assessing established breast cancer-associated markers.
10. Performing clean-environment and Docker execution tests.
11. Implementing automated CI validation.

These items should be treated as outstanding validation tasks rather than completed analyses.

The distinction between confirmed results, interpretations, limitations, and proposed work is essential for a scientifically defensible project report.



# Appendix A. Main Project Files

| File                         | Purpose                               |
| ---------------------------- | ------------------------------------- |
| `R/helpers.R`                | Reusable helper functions             |
| `R/steps.R`                  | Processing-stage implementation       |
| `R/pipeline.R`               | Legacy 24-stage Shiny pipeline        |
| `R/gsea.R`                   | Functional enrichment functionality   |
| `scripts/run_GSE103001.R`    | Dataset-specific analysis entry point |
| `scripts/config_GSE103001.R` | Dataset-specific configuration        |
| `app.R`                      | Shiny dashboard                       |
| `config.R`                   | Project configuration                 |
| `DESCRIPTION`                | R package metadata                    |
| `Dockerfile`                 | Container build specification         |
| `www/cinematic.css`          | Dashboard styling                     |

# Appendix B. Main Analysis Outputs

Primary analysis:

```
outputs/GSE103001_paired_edgeR_GSEA/
```

Sensitivity analysis:

```
outputs/GSE103001_sensitivity/
```

Important recorded reports:

- `report.md`
- `Scientific_Report.md`
- `sensitivity_report.md`
- `session_info.txt`

# Appendix C. Key Numerical Results

| Analysis component                             | Result |
| ---------------------------------------------- | ------ |
| Raw gene entries                               | 63,677 |
| Primary retained genes                         | 31,660 |
| Primary significant genes                      | 11,530 |
| Primary significant genes with \|LFC\| ≥ 1     | 4,692  |
| Primary GSEA mapped genes                      | 23,156 |
| Primary significant GO BP terms                | 1,660  |
| Sensitivity samples                            | 26     |
| Sensitivity complete pairs                     | 13     |
| Sensitivity significant genes                  | 8,315  |
| Sensitivity significant genes with \|LFC\| ≥ 1 | 4,112  |
| Shared genes                                   | 30,157 |
| Spearman correlation                           | 0.8594 |
| Shared significant pathways                    | 1,323  |
| Shared pathways with same NES direction        | 1,322  |
| Pipeline stages                                | 24     |
| Final validation checks passed                 | 8 / 8  |

**Report status:** Comprehensive project documentation based on the recorded implementation and analysis results.

**Important:** This report distinguishes completed and recorded results from proposed future development. It does not claim that external validation, clean Docker execution, or final GitHub publication has been completed unless independently verified.