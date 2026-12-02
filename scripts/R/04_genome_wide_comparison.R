
# ============================================================
# 04. GENOME-WIDE ASE COMPARISON
# ============================================================

setwd("~/CSB/BIO393/human_skeletal_evolution")

HC_results_lrt <- readRDS(
  "results/HC_results_lrt.rds"
)

hg_results_lrt <- readRDS(
  "results/hg_results_lrt.rds"
)

# ------------------------------------------------------------
# 1. COMBINE GENOME-WIDE ASE RESULTS
# ------------------------------------------------------------

HC_df <- as.data.frame(HC_results_lrt)
hg_df <- as.data.frame(hg_results_lrt)

ase_comparison <- merge(
    data.frame(
        gene = rownames(HC_df),
        chimp_log2FC = HC_df$log2FoldChange,
        chimp_padj = HC_df$padj
    ),
    data.frame(
        gene = rownames(hg_df),
        gorilla_log2FC = hg_df$log2FoldChange,
        gorilla_padj = hg_df$padj
    ),
    by = "gene"
)

# ------------------------------------------------------------
# 2. CLASSIFY GENOME-WIDE ASE PATTERNS
# ------------------------------------------------------------

chimp_sig <- !is.na(ase_comparison$chimp_padj) &
  ase_comparison$chimp_padj < 0.05

gorilla_sig <- !is.na(ase_comparison$gorilla_padj) &
  ase_comparison$gorilla_padj < 0.05

ase_comparison$pattern <- "Not significant in either"

ase_comparison$pattern[
  chimp_sig & gorilla_sig &
    ase_comparison$chimp_log2FC > 0 &
    ase_comparison$gorilla_log2FC > 0
] <- "Human-biased in both"

ase_comparison$pattern[
  chimp_sig & gorilla_sig &
    ase_comparison$chimp_log2FC < 0 &
    ase_comparison$gorilla_log2FC < 0
] <- "Ape-biased in both"

ase_comparison$pattern[
  chimp_sig & gorilla_sig &
    sign(ase_comparison$chimp_log2FC) !=
    sign(ase_comparison$gorilla_log2FC)
] <- "Opposite bias"

ase_comparison$pattern[
  chimp_sig & !gorilla_sig
] <- "Chimp comparison only"

ase_comparison$pattern[
  gorilla_sig & !chimp_sig
] <- "Gorilla comparison only"

table(ase_comparison$pattern)

# ------------------------------------------------------------
# 3. CALCULATE CORRELATION BETWEEN ASE COMPARISONS
# ------------------------------------------------------------

ase_correlation <- cor.test(
  ase_comparison$chimp_log2FC,
  ase_comparison$gorilla_log2FC,
  method = "spearman",
  exact = FALSE
)

ase_correlation

# ------------------------------------------------------------
# 4. IDENTIFY CONSISTENTLY HUMAN-BIASED GENES
# ------------------------------------------------------------

human_biased_candidates <- subset(
  ase_comparison,
  chimp_sig & gorilla_sig &
    chimp_log2FC > 0 &
    gorilla_log2FC > 0
)

human_biased_candidates$consistency_score <- pmin(
  human_biased_candidates$chimp_log2FC,
  human_biased_candidates$gorilla_log2FC
)

human_biased_candidates <- human_biased_candidates[
  order(-human_biased_candidates$consistency_score),
]

# ------------------------------------------------------------
# 5. IDENTIFY CONSISTENTLY APE-BIASED GENES
# ------------------------------------------------------------

ape_biased_candidates <- subset(
  ase_comparison,
  chimp_sig & gorilla_sig &
    chimp_log2FC < 0 &
    gorilla_log2FC < 0
)

ape_biased_candidates$consistency_score <- pmin(
  abs(ape_biased_candidates$chimp_log2FC),
  abs(ape_biased_candidates$gorilla_log2FC)
)

ape_biased_candidates <- ape_biased_candidates[
  order(-ape_biased_candidates$consistency_score),
]

head(human_biased_candidates, 20)

head(ape_biased_candidates, 20)

# ------------------------------------------------------------
# 6. SAVE COMPARISON RESULTS
# ------------------------------------------------------------

saveRDS(
  ase_comparison,
  "results/ase_comparison.rds"
)

saveRDS(
  ase_correlation,
  "results/ase_correlation.rds"
)

saveRDS(
  human_biased_candidates,
  "results/human_biased_candidates.rds"
)

saveRDS(
  ape_biased_candidates,
  "results/ape_biased_candidates.rds"
)