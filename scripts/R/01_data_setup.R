
# ============================================================
# 01. DATA SETUP
# ============================================================

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(grid)

project_dir <- "~/CSB/BIO393/human_skeletal_evolution"

setwd(project_dir)

dir.create("results", showWarnings = FALSE)

counts <- read.delim(
  "files/GSE316892_all_samples_read_counts.tsv",
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE
)

hg_samples <- c(
  "hg1-1", "hg1-2", "hg2-1", "hg2-3"
)

HC_samples <- c(
  "HC1-1", "HC1-2",
  "HC2-1", "HC2-2",
  "HC3-2", "HC3-3"
)

setup_data <- list(
  counts = counts,
  hg_samples = hg_samples,
  HC_samples = HC_samples,
  genes = genes
)

saveRDS(
  setup_data,
  "results/setup_data.rds"
)

dim(counts)
head(counts)
