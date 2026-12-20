# Paired Transcriptomic Analysis of ER-Positive, HER2-Negative Breast Tumor and Adjacent Normal Tissue

## Abstract

This project presents a reproducible RNA-seq analysis of paired breast tumor and adjacent normal tissue samples from the GEO dataset GSE103001. The dataset comprised 44 samples from 22 patients, with one tumor and one normal tissue sample per patient.

Raw gene-level counts were processed through a 24-stage R pipeline. Low-expression genes were filtered using the design-aware `edgeR::filterByExpr` method. Differential expression was assessed using DESeq2 with a paired design accounting for patient-level variation (`~ patient + group`). Functional enrichment was investigated using Gene Ontology Biological Process gene set enrichment analysis (GSEA), based on ranked DESeq2 Wald statistics.

Of 31,660 genes tested, 11,530 had adjusted p-values below 0.05. Applying an additional absolute log2 fold-change threshold of at least 1 identified 4,692 genes. GSEA returned 5,694 GO terms, of which 1,660 had adjusted p-values below 0.05. The gene of interest, CXCL8 (ENSG00000169429), was not significantly differentially expressed (log2FC = -0.181, adjusted p-value = 0.775).

The analysis is implemented as a reproducible R workflow with automated quality checks, result exports, figures, and a Shiny dashboard.

## 1. Introduction

RNA sequencing enables genome-wide investigation of transcriptional differences between biological conditions. Paired study designs are particularly useful when tumor and adjacent normal tissues are collected from the same individuals, because patient-level variability can be incorporated into the statistical model.

The objective of this project was to investigate transcriptional differences between breast tumor and adjacent normal tissue using a paired RNA-seq dataset and to identify biological processes associated with the observed expression patterns.

## 2. Materials and Methods

### 2.1 Dataset

The analysis used GEO accession GSE103001.

- Total samples: 44
- Patients: 22
- Tumor samples: 22
- Adjacent normal samples: 22
- Study design: paired
- Tissue context: ER-positive, HER2-negative breast cancer

Each patient contributed one tumor and one adjacent normal sample.

### 2.2 Data processing and quality control

Raw gene-level count files were assembled into a count matrix containing 63,677 genes and 44 samples.

Sample identifiers were matched between the count matrix and metadata. Patient identifiers and group labels were validated to ensure complete pairing.

Quality-control metrics included library size, detected genes, zero fraction, and the proportion of counts assigned to the most abundant gene.

Nine samples received a preliminary QC flag of CHECK, while 35 were classified as OK. These flags were used for quality review and did not automatically trigger sample exclusion.

### 2.3 Low-expression filtering

Lowly expressed genes were filtered using `edgeR::filterByExpr`, with the paired experimental design taken into account.

A total of 31,660 genes were retained for downstream differential expression analysis.

### 2.4 Differential expression analysis

Differential expression was performed using DESeq2.

The statistical model was:

```
~ patient + group
```

The contrast was Tumor versus Normal.

The primary multiple-testing threshold was an adjusted p-value below 0.05. A more stringent reporting subset additionally required an absolute log2 fold change of at least 1.

### 2.5 Gene set enrichment analysis

GO Biological Process enrichment was evaluated using `clusterProfiler::gseGO`.

Genes were ranked using DESeq2 Wald statistics. Ensembl identifiers were mapped to Entrez Gene identifiers before enrichment analysis. Duplicate Entrez identifiers were handled deterministically.

The enrichment analysis used the Benjamini–Hochberg adjustment procedure, with an adjusted p-value threshold of 0.05.

## 3. Results

### 3.1 Dataset and quality control

The final dataset contained 44 samples from 22 complete patient pairs.

The pipeline identified 35 samples with an OK QC status and 9 samples requiring further review. No automatic sample exclusion was performed.

### 3.2 Differential expression

A total of 31,660 genes were tested.

- Genes with adjusted p-value below 0.05: 11,530.
- Genes meeting both adjusted p-value below 0.05 and absolute log2 fold change of at least 1: 4,692.

These represent two distinct reporting thresholds and should not be interpreted interchangeably.

### 3.3 Gene of interest: CXCL8

CXCL8 (ENSG00000169429) showed the following results:

- Base mean: 29.52
- log2 fold change: -0.181
- Wald-test p-value: 0.653
- Adjusted p-value: 0.775

CXCL8 did not meet the statistical significance threshold in this dataset. Therefore, the analysis does not provide evidence of significant differential expression of this gene between the two groups.

### 3.4 GO Biological Process GSEA

GSEA returned 5,694 GO Biological Process terms, of which 1,660 had adjusted p-values below 0.05.

The most significant returned terms included angiogenesis, blood circulation, muscle system process, response to peptide hormone, DNA recombination, chromosome segregation, and cell-cycle checkpoint signaling.

Positive and negative normalized enrichment scores were observed. Given the Tumor-versus-Normal ranking direction, positive NES values indicate enrichment toward the tumor-associated end of the ranked gene list, whereas negative values indicate enrichment toward the normal-associated end.

These findings are exploratory functional associations and require biological interpretation, particularly because GO terms can overlap substantially in their gene membership.

## 4. Reproducibility and Software

The analysis was performed using:

- R 4.6.2
- DESeq2 1.54.1
- edgeR 5.0.0
- ggplot2 4.0.5
- clusterProfiler
- org.Hs.eg.db
- AnnotationDbi

A fixed random seed of 42 was used where applicable.

The workflow consists of 24 sequential processing and validation stages. It exports differential-expression tables, QC metrics, normalized expression matrices, enrichment results, figures, and a Markdown report.

The final run completed all 24 stages, and all eight final validation checks passed.

## 5. Limitations

1. Nine samples were flagged for additional QC review. Their influence on the results has not yet been assessed through a formal sensitivity analysis.
2. Approximately 27.53% of input Ensembl identifiers did not map in the GSEA identifier conversion step.
3. Approximately 0.92% of preranked statistics were tied, which may affect the ordering of genes with identical ranking statistics.
4. The relatively large number of significant genes warrants further assessment of normalization, sample-level effects, model assumptions, and potential confounding.
5. The analysis uses a single GEO dataset and does not constitute independent external validation.
6. GSEA findings are exploratory and do not establish causal biological mechanisms.

## 6. Conclusion

This project demonstrates an end-to-end, reproducible workflow for paired RNA-seq analysis, integrating quality control, design-aware gene filtering, differential expression testing, functional enrichment, automated reporting, and interactive visualization.

The analysis identified thousands of differentially expressed genes and enriched GO Biological Process terms. However, CXCL8 was not significantly differentially expressed in this dataset.

The workflow provides a technical and analytical foundation for further transcriptomic investigation. Independent validation and sensitivity analyses are required before drawing strong biological conclusions.