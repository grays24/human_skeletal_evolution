
# ============================================================
# 02 - ALIGN UPSTREAM GENE SEQUENCES USING MAFFT
# ============================================================

from pathlib import Path
import shutil
import subprocess

from Bio import AlignIO, SeqIO

# ============================================================
# 1. PROJECT SETUP
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parent.parent

INPUT_DIR = PROJECT_DIR / "gene_sequences"
OUTPUT_DIR = PROJECT_DIR / "gene_alignments"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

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

EXPECTED_SPECIES = {
    "human",
    "chimpanzee",
    "gorilla",
    }

# ============================================================
# 2. CHECK INPUT DIRECTORY
# ============================================================

if not INPUT_DIR.exists():
    raise FileNotFoundError(
        f"Sequence directory not found: {INPUT_DIR}\n"
        "Run 01_extract_upstream.py first."
    )

# ============================================================
# 3. LOCATE MAFFT
# ============================================================

mafft_path = shutil.which("mafft")

if mafft_path is None:
    raise RuntimeError(
        "MAFFT was not found. Check your installation.")

print("MAFFT found:", mafft_path)

# ============================================================
# 4. ALIGN EACH TARGET GENE
# ============================================================

for gene in TARGET_GENES:

    input_file = INPUT_DIR / f"{gene}.fasta"

    output_file = OUTPUT_DIR / f"{gene}_aligned.fasta"

    if not input_file.exists():
        raise FileNotFoundError(
            f"Missing input file: {input_file}")

    records = list(SeqIO.parse(input_file, "fasta"))

    observed_species = {
        record.id.rsplit("_", 1)[-1]
        for record in records
    }

    if len(records) != 3 or observed_species != EXPECTED_SPECIES:
        raise ValueError(
            f"Incorrect sequences or species for {gene}")

    print(f"\nAligning {gene}...")

    with open(output_file, "w") as output:

        subprocess.run(
            [
                mafft_path,
                "--auto",
                "--quiet",
                str(input_file),
            ],
            stdout=output,
            stderr=subprocess.PIPE,
            text=True,
            check=True,
        )

    alignment = AlignIO.read(
        output_file,
        "fasta"
    )

    lengths = {len(record.seq) for record in alignment}

    if len(alignment) != 3 or len(lengths) != 1:
        raise ValueError(
            f"Invalid alignment for {gene}")

    print(f"Completed: {gene} | "
          f"{alignment.get_alignment_length():,} alignment columns")

# ============================================================
# 5. FINAL ALIGNMENT SUMMARY
# ============================================================

print("\nMAFFT ALIGNMENT SUMMARY")

for gene in TARGET_GENES:

    alignment = AlignIO.read(
        OUTPUT_DIR / f"{gene}_aligned.fasta",
        "fasta"
    )

    print(
        f"{gene:12s} "
        f"{len(alignment):2d} sequences | "
        f"{alignment.get_alignment_length():,} alignment columns"
    )

print("\nAll eight gene alignments completed successfully.")
