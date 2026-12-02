
# ============================================================
# 03 - CALCULATE UPSTREAM SEQUENCE CONSERVATION
# ============================================================

from pathlib import Path
from itertools import combinations

import pandas as pd
from Bio import AlignIO


# ============================================================
# 1. PROJECT SETUP
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parent.parent

ALIGNMENT_DIR = PROJECT_DIR / "gene_alignments"
RESULTS_DIR = PROJECT_DIR / "results"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)

TARGET_GENES = [
    "CYFIP2",
    "IFI16",
    "NACA",
    "PPP1R14B",
    "RPL23",
    "RPL35",
    "SRP14",
    "SRPX2",
]

FOCUS_GENES = [
    "CYFIP2",
    "IFI16",
    "RPL23",
    "RPL35",
    "SRP14",
]

SPECIES = [
    "human",
    "chimpanzee",
    "gorilla",
]

SPECIES_PAIRS = list(combinations(SPECIES, 2))

# ============================================================
# 2. CHECK ALIGNMENT DIRECTORY
# ============================================================

if not ALIGNMENT_DIR.exists():
    raise FileNotFoundError(
        f"Alignment directory not found: {ALIGNMENT_DIR}\n"
        "Run 02_align_sequences.py first."
    )

# ============================================================
# 3. DEFINE PAIRWISE CONSERVATION CALCULATION
# ============================================================

def calculate_conservation(seq1, seq2):

    if len(seq1) != len(seq2):
        raise ValueError(
            "Aligned sequences must have equal lengths."
        )

    matches = substitutions = comparable = 0

    one_gap = both_gaps = ambiguous = 0

    for base1, base2 in zip(seq1.upper(), seq2.upper()):

        if base1 == "-" and base2 == "-":
            both_gaps += 1

        elif base1 == "-" or base2 == "-":
            one_gap += 1

        elif base1 in "ATGC" and base2 in "ATGC":

            comparable += 1

            if base1 == base2:
                matches += 1
            else:
                substitutions += 1

        else:
            ambiguous += 1

    alignment_length = len(seq1)

    return {
        "Identity (%)": (
            round(matches / comparable * 100, 2) 
            if comparable else None
        ),
            
        "Alignment coverage (%)": (
            round(comparable / alignment_length * 100, 2)
            if alignment_length else None
        ),
        "Comparable positions": comparable,
        "Substitutions": substitutions,
        "One-gap positions": one_gap,
        "Both-gap positions": both_gaps,
        "Ambiguous positions": ambiguous,
        "Alignment length": alignment_length,
    }

# ============================================================
# 4. CALCULATE CONSERVATION FOR ALL EIGHT GENES
# ============================================================

conservation_results = []
alignment_diagnostics = []

for gene in TARGET_GENES:

    alignment_file = (
        ALIGNMENT_DIR / f"{gene}_aligned.fasta"
    )

    if not alignment_file.exists():
        raise FileNotFoundError(
            f"Missing alignment: {alignment_file}\n"
            "Run 02_align_sequences.py first."
        )

    alignment = AlignIO.read(
        alignment_file,
        "fasta"
    )

    if len(alignment) != 3:
        raise ValueError(
            f"{gene} alignment must contain three sequences."
        )

    sequences = {}

    for record in alignment:

        species = record.id.rsplit("_", 1)[-1]
        sequence = str(record.seq).upper()

        if species not in SPECIES or species in sequences:
            raise ValueError(
                f"Unexpected or duplicated species in {gene}: {record.id}"
            )

        sequences[species] = sequence

        alignment_diagnostics.append({
            "Gene": gene,
            "Species": species,
            "Alignment length": len(sequence),
            "Gap count": sequence.count("-"),
            "Non-gap bases": len(sequence.replace("-", "")),
            "Ambiguous bases": sum(
                base not in "ATGC-"
                for base in sequence),
        })

    if set(sequences) != set(SPECIES):
        raise ValueError(
            f"Missing species in {gene} alignment."
        )

    for species1, species2 in SPECIES_PAIRS:

        conservation_results.append({
            "Gene": gene,
            "Comparison": f"{species1} vs {species2}",
            **calculate_conservation(
                sequences[species1],
                sequences[species2]
            ),
        })

# ============================================================
# 5. CREATE RESULTS TABLES
# ============================================================

conservation_df = pd.DataFrame(
    conservation_results
)

diagnostics_df = pd.DataFrame(
    alignment_diagnostics
)

final_conservation_df = conservation_df[
    conservation_df["Gene"].isin(FOCUS_GENES)
].copy()

for df in [conservation_df, final_conservation_df]:
    
    df["Gene"] = pd.Categorical(
        df["Gene"],
        categories=FOCUS_GENES if df is final_conservation_df else TARGET_GENES,
        ordered=True
    )
    df.sort_values(["Gene", "Comparison"], inplace = True)
    df["Gene"] = df["Gene"].astype(str)

diagnostics_df.sort_values(
    ["Gene", "Species"],
    inplace=True
)

# ============================================================
# 6. SAVE RESULTS
# ============================================================

conservation_df.to_csv(
    RESULTS_DIR / "all_gene_conservation.csv",
    index=False
)

final_conservation_df.to_csv(
    RESULTS_DIR / "five_gene_conservation.csv",
    index=False
)

diagnostics_df.to_csv(
    RESULTS_DIR / "alignment_diagnostics.csv",
    index=False
)

# ============================================================
# 7. DISPLAY RESULTS
# ============================================================

print("\nALL EIGHT GENES: CONSERVATION RESULTS")
print("=" * 65)

print(conservation_df.to_string(index=False))

print("\nFIVE FOCUS GENES")
print("=" * 65)

print(final_conservation_df.to_string(index=False))

print("\nALIGNMENT DIAGNOSTICS")
print(diagnostics_df.to_string(index=False))

print("\nConservation analysis completed successfully.")
