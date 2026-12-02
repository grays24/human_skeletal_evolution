
# ============================================================
# 02. HUMAN–CHIMPANZEE ALLELE-SPECIFIC EXPRESSION
# ============================================================

library(DESeq2)

setwd("~/CSB/BIO393/human_skeletal_evolution")

setup_data <- readRDS("results/setup_data.rds")

counts <- setup_data$counts
HC_samples <- setup_data$HC_samples

# ------------------------------------------------------------
# 1. CREATE HUMAN-CHIMPANZEE COUNT MATRIX
# ------------------------------------------------------------

human_cols <- match(
  paste0(HC_samples, "_human_counts"),
  colnames(counts)
)

chimp_cols <- match(
  paste0(HC_samples, "_chimp_counts"),
  colnames(counts)
)

stopifnot(
  !anyNA(human_cols),
  !anyNA(chimp_cols)
)

HC_deseq_counts <- as.matrix(
  cbind(
    counts[, human_cols],
    counts[, chimp_cols]
  )
)

colnames(HC_deseq_counts) <- c(
  paste0(HC_samples, "_human"),
  paste0(HC_samples, "_chimp")
)

# ------------------------------------------------------------
# 2. CREATE SAMPLE INFORMATION
# ------------------------------------------------------------

HC_coldata <- data.frame(
  sample = factor(rep(HC_samples, 2)),
  allele = factor(
    rep(c("human", "chimp"), each = length(HC_samples)),
    levels = c("chimp", "human")
  ),
    row.names = colnames(HC_deseq_counts)
)

# ------------------------------------------------------------
# 3. RUN DESEQ2 LIKELIHOOD RATIO TEST
# ------------------------------------------------------------

dds_HC <- DESeqDataSetFromMatrix(
  countData = HC_deseq_counts,
  colData = HC_coldata,
  design = ~ sample + allele
)

dds_HC <- DESeq(
  dds_HC,
  test = "LRT",
  reduced = ~ sample
)

HC_results_lrt <- results(
  dds_HC,
  name = "allele_human_vs_chimp"
)

rownames(HC_results_lrt) <- rownames(HC_deseq_counts)

# ------------------------------------------------------------
# 4. INSPECT RESULTS
# ------------------------------------------------------------

sum(HC_results_lrt$padj < 0.05, na.rm = TRUE)

HC_df <- as.data.frame(HC_results_lrt)

head(HC_df)

# ------------------------------------------------------------
# 5. SAVE RESULTS
# ------------------------------------------------------------

saveRDS(
  HC_results_lrt,
  "results/HC_results_lrt.rds"
)

saveRDS(
  dds_HC,
  "results/dds_HC.rds"
)

saveRDS(
  HC_deseq_counts,
  "results/HC_deseq_counts.rds"
)
