
# ============================================================
# 05. GENE ANNOTATION AND SELECTION
# ============================================================

setwd("~/CSB/BIO393/human_skeletal_evolution")

# Load genome-wide ASE comparison results. 
ase_comparison <- readRDS(
  "results/ase_comparison.rds"
)

# ------------------------------------------------------------
# 1. READ HUMAN GRCh38 GFF ANNOTATION
# ------------------------------------------------------------

gff_file <- paste0(
  "reference_genomes/human_GRCh38/",
  "ncbi_dataset/data/GCF_000001405.40/genomic.gff"
)

gff <- read.delim(
  gff_file,
  header = FALSE,
  sep = "\t",
  comment.char = "#",
  quote = "",
  stringsAsFactors = FALSE
)

gene_rows <- gff[gff$V3 == "gene", ]

# ------------------------------------------------------------
# 2. EXTRACT GENE IDENTIFIERS, SYMBOLS, AND BIOTYPES
# ------------------------------------------------------------

extract_gff_value <- function(x, pattern) {
  
  matches <- regmatches(
    x,
    regexec(pattern, x)
  )
  
  vapply(
    matches,
    function(z) {
      if (length(z) >= 2) z[2] else NA_character_
    },
    character(1)
  )
}

human_biotypes <- data.frame(
  symbol = extract_gff_value(
    gene_rows$V9,
    "gene=([^,;]+)"
  ),
  biotype = extract_gff_value(
    gene_rows$V9,
    "gene_biotype=([^;]+)"
  ),
  stringsAsFactors = FALSE
)

human_biotypes <- unique(na.omit(human_biotypes))

# ------------------------------------------------------------
# 3. MERGE GENE ANNOTATIONS WITH ASE RESULTS
# ------------------------------------------------------------

ase_annotated <- merge(
  ase_comparison,
  human_biotypes,
  by.x = "gene",
  by.y = "symbol"
)

ase_protein_coding <- subset(
  ase_annotated,
  biotype == "protein_coding" &
    !grepl("^MT-", gene)
)

# ------------------------------------------------------------
# 4. SELECT HUMAN- AND APE-BIASED CANDIDATES
# ------------------------------------------------------------

human_candidates <- subset(
  ase_protein_coding,
  chimp_padj < 0.05 &
    gorilla_padj < 0.05 &
    chimp_log2FC > 0 &
    gorilla_log2FC > 0
)

ape_candidates <- subset(
    ase_protein_coding,
    chimp_padj < 0.05 & gorilla_padj < 0.05 &
    chimp_log2FC < 0 & gorilla_log2FC < 0
    )

human_candidates$consistency_score <- pmin(
  human_candidates$chimp_log2FC,
  human_candidates$gorilla_log2FC
)

ape_candidates$consistency_score <- pmin(
    abs(ape_candidates$chimp_log2FC),
    abs(ape_candidates$gorilla_log2FC)
)

human_candidates <- human_candidates[
  order(-human_candidates$consistency_score),
]

ape_candidates <- ape_candidates[
    order(-ape_candidates$consistency_score),
]

human_candidates_unique <- human_candidates[
    !duplicated(human_candidates$gene),
]

ape_candidates_unique <- ape_candidates[
    !duplicated(ape_candidates$gene),
]

# ------------------------------------------------------------
# 5. RANK GENES BY THE LARGER ADJUSTED P-VALUE
# ACROSS THE TWO COMPARISONS
# ------------------------------------------------------------

human_candidates_unique$combined_padj <- pmax(
  human_candidates_unique$chimp_padj,
  human_candidates_unique$gorilla_padj
)

ape_candidates_unique$combined_padj <- pmax(
  ape_candidates_unique$chimp_padj,
  ape_candidates_unique$gorilla_padj
)

# ------------------------------------------------------------
# 6. SELECT THE TOP 10 HUMAN-BIASED GENES
# ------------------------------------------------------------

top10_human <- head(
  human_candidates_unique[
    order(human_candidates_unique$combined_padj),
  ],
  10
)

# ------------------------------------------------------------
# 7. SELECT THE TOP 10 APE-BIASED GENES
# ------------------------------------------------------------

top10_ape <- head(
  ape_candidates_unique[
    order(ape_candidates_unique$combined_padj),
  ],
  10
)

# ------------------------------------------------------------
# 8. COMBINE INTO A BALANCED SET OF 20 GENES. 
# ------------------------------------------------------------

top20_balanced <- rbind(
  top10_human,
  top10_ape
)

selected_genes <- top20_balanced$gene

stopifnot(
  length(top10_human$gene) == 10,
  length(top10_ape$gene) == 10,
  !anyDuplicated(selected_genes)
)

top20_balanced[, c(
  "gene",
  "chimp_log2FC",
  "chimp_padj",
  "gorilla_log2FC",
  "gorilla_padj",
  "combined_padj"
)]

# ------------------------------------------------------------
# 9. CREATE FINAL ASE LOG2 FOLD-CHANGE MATRIX
# ------------------------------------------------------------

HC_lrt_df <- as.data.frame(
  readRDS("results/HC_results_lrt.rds"))

hg_lrt_df <- as.data.frame(
  readRDS("results/hg_results_lrt.rds"))

stopifnot(
  all(selected_genes %in% rownames(HC_lrt_df)),
  all(selected_genes %in% rownames(hg_lrt_df))
)

ase_lfc_matrix <- cbind(
  "Human vs. Chimpanzee" =
    HC_lrt_df[selected_genes, "log2FoldChange"],
  "Human vs. Gorilla" =
    hg_lrt_df[selected_genes, "log2FoldChange"]
)

rownames(ase_lfc_matrix) <- selected_genes

round(ase_lfc_matrix, 2)

# ------------------------------------------------------------
# 10. SAVE FINAL GENE SELECTION AND MATRIX
# ------------------------------------------------------------

saveRDS(top20_balanced, "results/top20_balanced.rds")

saveRDS(ase_lfc_matrix, "results/ase_lfc_matrix.rds")

write.csv(top20_balanced, "results/top20_balanced.csv", row.names = FALSE)

write.csv(ase_lfc_matrix, "results/ase_lfc_matrix.csv")
