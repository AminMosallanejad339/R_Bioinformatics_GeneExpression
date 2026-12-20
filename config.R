# ======================================================================
#  Project configuration
#  Edit only this file to run the pipeline on your own data.
# ======================================================================
cfg <- list(
  counts_file   = "data/demo/counts.csv",
  metadata_file = "data/demo/metadata.csv",
  sample_col    = "sample",
  group_col     = "group",
  control_level = "Control",
  case_level    = "Treated",
  gene_of_interest = "CXCL8",

  # Differential expression engine: "deseq2" (recommended) or "ttest"
  de_method     = "deseq2",
  test          = "t",          # used only when de_method == "ttest"

  cpm_min       = 1,
  min_samples   = NULL,
  fdr_cutoff    = 0.05,
  lfc_cutoff    = 1,
  top_n_heatmap = 30,
  top_n_layered = 6,
  seed          = 42,
  out_dir       = "outputs",
  project_title = "Gene Expression Analysis - Final Project"
)