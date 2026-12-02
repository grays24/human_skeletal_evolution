
# ============================================================
# 04 - VISUALIZE EXPRESSION AND UPSTREAM CONSERVATION
# ============================================================

from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# 1. PROJECT SETUP
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parent.parent

RESULTS_DIR = PROJECT_DIR / "results"

CONSERVATION_FILE = (
    RESULTS_DIR / "five_gene_conservation.csv"
)

FOCUS_GENES = [
    "CYFIP2",
    "IFI16",
    "RPL23",
    "RPL35",
    "SRP14",
]

COMPARISON_ORDER = [
    "human vs chimpanzee",
    "human vs gorilla",
]

# ============================================================
# 2. CHECK AND LOAD INPUT FILES
# ============================================================

if not CONSERVATION_FILE.exists():
    raise FileNotFoundError(
        f"Conservation results not found: {CONSERVATION_FILE}\n"
        "Run 03_calculate_conservation.py first."
    )

conservation_df = pd.read_csv(CONSERVATION_FILE)

# ============================================================
# 3. VALIDATE INPUT DATA
# ============================================================

identity_matrix = conservation_df.pivot(
    index="Gene",
    columns="Comparison",
    values="Identity (%)"
).reindex(
    index=FOCUS_GENES,
    columns=COMPARISON_ORDER
)

coverage_matrix = conservation_df.pivot(
    index="Gene",
    columns="Comparison",
    values="Alignment coverage (%)"
).reindex(
    index=FOCUS_GENES,
    columns=COMPARISON_ORDER
)

if identity_matrix.isna().any().any():
    raise ValueError("Missing sequence identity values.")

if coverage_matrix.isna().any().any():
    raise ValueError("Missing alignment coverage values.")

# ============================================================
# 4. IDENTITY AND COVERAGE HEATMAPS
# ============================================================

fig, axes = plt.subplots(
    1,
    2,
    figsize=(14, 6)
)

heatmaps = [
    (identity_matrix, "Upstream Sequence Identity (%)"),
    (coverage_matrix, "Alignment Coverage (%)"),
]

for ax, (data, title) in zip(axes, heatmaps):

    image = ax.imshow(
        data.values,
        aspect="auto"
    )

    ax.set_title(title, fontsize=13)

    ax.set_xticks(range(len(COMPARISON_ORDER)))
    ax.set_xticklabels(
        COMPARISON_ORDER,
        rotation=25,
        ha="right"
    )

    ax.set_yticks(range(len(FOCUS_GENES)))
    ax.set_yticklabels(FOCUS_GENES)

    for i in range(data.shape[0]):

        for j in range(data.shape[1]):

            ax.text(
                j,
                i,
                f"{data.iloc[i, j]:.2f}%",
                ha="center",
                va="center"
            )

    fig.colorbar(
        image,
        ax=ax,
        fraction=0.046,
        pad=0.04
    )

fig.suptitle(
    "Conservation of Upstream Regulatory Regions",
    fontsize=15
)

fig.tight_layout()

fig.savefig(
    RESULTS_DIR / "upstream_conservation_comparison.png",
    dpi=300,
    bbox_inches="tight"
)

fig.savefig(
    RESULTS_DIR / "upstream_conservation_comparison.pdf",
    bbox_inches="tight"
)

plt.show()
plt.close(fig)

print("\nUpstream conservation heatmaps completed.")

print("Figures saved in:")
print(RESULTS_DIR)
