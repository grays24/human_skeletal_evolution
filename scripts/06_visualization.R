
# ============================================================
# 06. VISUALIZATIONS
# ============================================================

library(ggplot2)
library(pheatmap)
library(grid)

setwd("~/CSB/BIO393/human_skeletal_evolution")

dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# LOAD SAVED ANALYSIS RESULTS
# ------------------------------------------------------------

HC_results_lrt <- readRDS(
  "results/HC_results_lrt.rds"
)

hg_results_lrt <- readRDS(
  "results/hg_results_lrt.rds"
)

ase_comparison <- readRDS(
  "results/ase_comparison.rds"
)

ase_lfc_matrix <- readRDS(
  "results/ase_lfc_matrix.rds"
)


# ============================================================
# 1. PREPARE VOLCANO PLOT DATA
# ============================================================

HC_volcano_data <- as.data.frame(HC_results_lrt)

HC_volcano_data$gene <- rownames(HC_volcano_data)

HC_volcano_data$significance <- "Not significant"

HC_volcano_data$significance[
  !is.na(HC_volcano_data$padj) &
    HC_volcano_data$padj < 0.05 &
    HC_volcano_data$log2FoldChange > 0
] <- "Higher in human"

HC_volcano_data$significance[
  !is.na(HC_volcano_data$padj) &
    HC_volcano_data$padj < 0.05 &
    HC_volcano_data$log2FoldChange < 0
] <- "Higher in chimpanzee"


hg_volcano_data <- as.data.frame(hg_results_lrt)

hg_volcano_data$gene <- rownames(hg_volcano_data)

hg_volcano_data$significance <- "Not significant"

hg_volcano_data$significance[
  !is.na(hg_volcano_data$padj) &
    hg_volcano_data$padj < 0.05 &
    hg_volcano_data$log2FoldChange > 0
] <- "Higher in human"

hg_volcano_data$significance[
  !is.na(hg_volcano_data$padj) &
    hg_volcano_data$padj < 0.05 &
    hg_volcano_data$log2FoldChange < 0
] <- "Higher in gorilla"


# ============================================================
# 2. CREATE VOLCANO PLOT COLORS
# ============================================================

volcano_colors <- c(
  "Higher in human" = "#B85C70",
  "Higher in chimpanzee" = "#527DAA",
  "Higher in gorilla" = "#527DAA",
  "Not significant" = "grey75"
)


# ============================================================
# 3. HUMAN–CHIMPANZEE VOLCANO PLOT
# ============================================================

HC_volcano <- ggplot(
  HC_volcano_data,
  aes(
    x = log2FoldChange,
    y = -log10(pmax(padj, 1e-300)),
    color = significance
  )
) +
  geom_point(alpha = 0.6, size = 0.8) +
  scale_color_manual(values = volcano_colors) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  labs(
    title = "Human vs. Chimpanzee Allele-Specific Expression",
    x = "Human vs. Chimpanzee log2 Fold Change",
    y = "-log10 Adjusted p-value",
    color = "Expression bias"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5)
  )


# ============================================================
# 4. HUMAN–GORILLA VOLCANO PLOT
# ============================================================

hg_volcano <- ggplot(
  hg_volcano_data,
  aes(
    x = log2FoldChange,
    y = -log10(pmax(padj, 1e-300)),
    color = significance
  )
) +
  geom_point(alpha = 0.6, size = 0.8) +
  scale_color_manual(values = volcano_colors) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  labs(
    title = "Human vs. Gorilla Allele-Specific Expression",
    x = "Human vs. Gorilla log2 Fold Change",
    y = "-log10 Adjusted p-value",
    color = "Expression bias"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5)
  )


# ============================================================
# 5. GENOME-WIDE ASE SCATTERPLOT
# ============================================================

ase_scatter <- ggplot(
  ase_comparison,
  aes(
    x = chimp_log2FC,
    y = gorilla_log2FC,
    color = pattern
  )
) +
  geom_point(alpha = 0.6, size = 0.8) +
  scale_color_manual(
    values = c(
      "Human-biased in both" = "#B85C70",
      "Ape-biased in both" = "#527DAA",
      "Opposite bias" = "#9270A8",
      "Chimp comparison only" = "#C58A43",
      "Gorilla comparison only" = "#4D927D",
      "Not significant in either" = "grey75"
    )
  ) +
  labs(
    title = "Allele-Specific Expression: Human–Chimpanzee vs. Human–Gorilla",
    x = "Human vs. Chimpanzee log2 fold change",
    y = "Human vs. Gorilla log2 fold change",
    color = "ASE pattern"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "right"
  )


# ============================================================
# 6. TOP 20 GENOME-WIDE CANDIDATE GENE ASE HEATMAP
# ============================================================

ase_colors <- colorRampPalette(
  c("#8872B5", "white", "#568B70")
)(100)

ase_breaks <- seq(-6, 6, length.out = 101)

ase_lfc_matrix_plot <- pmax(
  pmin(ase_lfc_matrix, 6),
  -6
)

ase_heatmap <- pheatmap(
  ase_lfc_matrix_plot,
  color = ase_colors,
  breaks = ase_breaks,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  main = "Allele-Specific Expression Across Human–Ape Hybrids",
  angle_col = 0,
  fontsize = 11,
  fontsize_row = 10,
  fontsize_col = 12,
  cellwidth = 150,
  cellheight = 20,
  display_numbers = TRUE,
  number_format = "%.2f",
  silent = TRUE
)


# ============================================================
# 7. SAVE PLOTS TO THE FIGURES FOLDER
# ============================================================

ggsave(
  "results/figures/HC_volcano.png",
  plot = HC_volcano,
  width = 10,
  height = 7,
  dpi = 300
)

ggsave(
  "results/figures/hg_volcano.png",
  plot = hg_volcano,
  width = 10,
  height = 7,
  dpi = 300
)

ggsave(
  "results/figures/ase_scatter.png",
  plot = ase_scatter,
  width = 10,
  height = 7,
  dpi = 300
)

pdf(
  "results/figures/ase_heatmap.pdf",
  width = 12,
  height = 9
)

grid::grid.newpage()
grid::grid.draw(ase_heatmap$gtable)

dev.off()


# ============================================================
# 8. PRINT ALL PLOTS IN SEPARATE WINDOWS
# ============================================================

quartz(width = 10, height = 7)
print(HC_volcano)

quartz(width = 10, height = 7)
print(hg_volcano)

quartz(width = 10, height = 7)
print(ase_scatter)

quartz(width = 12, height = 9)
grid::grid.newpage()
grid::grid.draw(ase_heatmap$gtable)
