
# ============================================================
# 03. HUMAN–GORILLA ALLELE-SPECIFIC EXPRESSION
# ============================================================

library(DESeq2)

setwd("~/CSB/BIO393/human_skeletal_evolution")

setup_data <- readRDS("results/setup_data.rds")

counts <- setup_data$counts
hg_samples <- setup_data$hg_samples

# ------------------------------------------------------------
# 1. CREATE HUMAN-GORILLA COUNT MATRIX
# ------------------------------------------------------------

human_cols <- match(
  paste0(hg_samples, "_human_counts"),
  colnames(counts)
)

gorilla_cols <- match(
  paste0(hg_samples, "_gorilla_counts"),
  colnames(counts)
)

stopifnot(
  !anyNA(human_cols),
  !anyNA(gorilla_cols)
)

hg_deseq_counts <- as.matrix(
  cbind(
    counts[, human_cols],
    counts[, gorilla_cols]
  )
)

colnames(hg_deseq_counts) <- c(
  paste0(hg_samples, "_human"),
  paste0(hg_samples, "_gorilla")
)

# ------------------------------------------------------------
# 2. CREATE SAMPLE INFORMATION 
# ------------------------------------------------------------

hg_coldata <- data.frame(
  sample = factor(rep(hg_samples, 2)),
  allele = factor(
    rep(c("human", "gorilla"), each = length(hg_samples)),
    levels = c("gorilla", "human")
  ),
  row.names = colnames(hg_deseq_counts)
)

# ------------------------------------------------------------
# 3. RUN DESEQ2 LIKELIHOOD RATIO TEST
# ------------------------------------------------------------

dds_hg <- DESeqDataSetFromMatrix(
  countData = hg_deseq_counts,
  colData = hg_coldata,
  design = ~ sample + allele
)

dds_hg <- DESeq(
  dds_hg,
  test = "LRT",
  reduced = ~ sample
)

hg_results_lrt <- results(
  dds_hg,
  name = "allele_human_vs_gorilla"
)

rownames(hg_results_lrt) <- rownames(hg_deseq_counts)

# ------------------------------------------------------------
# 4. INSPECT RESULTS
# ------------------------------------------------------------

sum(hg_results_lrt$padj < 0.05, na.rm = TRUE)

# ------------------------------------------------------------
# 5. SAVE RESULTS
# ------------------------------------------------------------

saveRDS(
  hg_results_lrt,
  "results/hg_results_lrt.rds"
)

saveRDS(
  dds_hg,
  "results/dds_hg.rds"
)

saveRDS(
  hg_deseq_counts,
  "results/hg_deseq_counts.rds"
)
