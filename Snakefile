rule all:
    input: "outputs/report.md"

rule pipeline:
    input: "config.R", "data/counts.csv", "data/metadata.csv"
    output: "outputs/report.md"
    shell: "Rscript run_pipeline.R"