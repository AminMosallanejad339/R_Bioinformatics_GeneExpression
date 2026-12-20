rule all:
    input:
        "outputs/GSE103001_paired_edgeR_GSEA/report.md"

rule gse103001_pipeline:
    input:
        "scripts/run_GSE103001.R",
        "scripts/config_GSE103001.R",
        "scripts/prepare_GSE103001.R",
        "data/GSE103001/processed/counts.csv",
        "data/GSE103001/processed/metadata.csv"
    output:
        "outputs/GSE103001_paired_edgeR_GSEA/report.md"
    shell:
        "Rscript scripts/run_GSE103001.R"
