
# ============================================================
# 01 - EXTRACT UPSTREAM GENE SEQUENCES
# ============================================================

from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


# ============================================================
# 1. PROJECT SETUP
# ============================================================

PROJECT_DIR = Path(__file__).resolve().parent.parent

REFERENCE_DIRS = {
    "human": PROJECT_DIR / "reference_genomes" / "human_GRCh38",
    "chimpanzee": PROJECT_DIR / "reference_genomes" / "chimpanzee_panTro6",
    "gorilla": PROJECT_DIR / "reference_genomes" / "gorilla_gorGor6",
}

SPECIES_MAPPING = {
    "human": "human_GRCh38",
    "chimpanzee": "chimpanzee_panTro6",
    "gorilla": "gorilla_gorGor6",
}

ANNOTATION_FILE = PROJECT_DIR / "gene_matches.txt"

OUTPUT_DIR = PROJECT_DIR / "gene_sequences"
RESULTS_DIR = PROJECT_DIR / "results"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

UPSTREAM_LENGTH = 2000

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

SPECIES_ORDER = ["human", "chimpanzee", "gorilla"]


# ============================================================
# 2. CHECK INPUT FILES
# ============================================================

if not ANNOTATION_FILE.exists():
    raise FileNotFoundError(
        f"Missing annotation file: {ANNOTATION_FILE}"
    )

fasta_files = {}

for species, directory in REFERENCE_DIRS.items():
    
    if not directory.exists():
        raise FileNotFoundError(
            f"Missing reference directory: {directory}"
        )

    matches = sorted({
        path
        for pattern in ("*.fna", "*.fa", "*.fasta")
        for path in directory.rglob(pattern)
    })

    if len(matches) != 1:
        raise RuntimeError(
            f"Expected one FASTA file for {species}, found {len(matches)}: "
            f"{matches}"
        )

    fasta_files[species] = matches[0]
    print(f"{species} genome: {matches[0].name}")


# ============================================================
# 3. PARSE GENE ANNOTATIONS
# ============================================================

annotations = {name: [] for name in SPECIES_MAPPING.values()}
current_species = None

with open(ANNOTATION_FILE, "r") as file:

    for line_number, line in enumerate(file, start=1):

        line = line.strip()

        if not line:
            continue

        if line.startswith("====="):

            current_species = line.strip("= ").strip()

            if current_species not in annotations:
                raise ValueError(
                    f"Unexpected species on line {line_number}")
           
            continue

        if current_species is None:
            raise ValueError(
                f"Missing species header on line {line_number}")

        fields = line.split("\t")

        if len(fields) != 7:
            raise ValueError(
                f"Expected 7 columns on line {line_number}")

        gene, gene_id, biotype, chromosome, start, end, strand = fields

        if gene in TARGET_GENES and biotype == "protein_coding":
            annotations[current_species].append({
                "gene": gene,
                "gene_id": gene_id,
                "biotype": biotype,
                "chromosome": chromosome,
                "start": int(start),
                "end": int(end),
                "strand": strand,
            })

# ============================================================
# 4. VALIDATE ANNOTATION COVERAGE
# ============================================================

for species, header in SPECIES_MAPPING.items():

    found = {item["gene"] for item in annotations[header]}
    missing = set(TARGET_GENES) - found

    if missing:
        raise ValueError(
            f"Missing genes for {species}: {sorted(missing)}"
        )

    print(
        f"{species}: found {len(found)} target genes"
    )


# ============================================================
# 5. INDEX REFERENCE GENOMES
# ============================================================

genome_indexes = {}

try:

    for species, fasta in fasta_files.items():

        genome_indexes[species] = SeqIO.index(
            str(fasta),
            "fasta"
        )

    sequences_by_gene = {}

    for species in SPECIES_ORDER:

        genome = genome_indexes[species]
        header = SPECIES_MAPPING[species]

        for item in annotations[header]:

            gene = item["gene"]
            chromosome = item["chromosome"]
            start = item["start"]
            end = item["end"]
            strand = item["strand"]

            if chromosome not in genome:

                raise KeyError(
                    f"Chromosome {chromosome} for {gene} in {species}")

            chromosome_sequence = genome[chromosome].seq
            chromosome_length = len(chromosome_sequence)

            if start < 1 or end < start or end > chromosome_length:
                raise ValueError(
                    f"Invalid coordinates for {gene} in {species}")

            if strand == "+":
                sequence = chromosome_sequence[
                    max(0, start - 1 - UPSTREAM_LENGTH):start - 1
                ]

            elif strand == "-":
                sequence = chromosome_sequence[
                    end:min(chromosome_length, end + UPSTREAM_LENGTH)
                ].reverse_complement()
                    

            else:

                raise ValueError(
                    f"Unexpected strand for {gene}: {strand}"
                )

            sequences_by_gene.setdefault(gene, {})[species] = sequence

    # ========================================================
    # 6. VALIDATE EXTRACTED SEQUENCES
    # ========================================================

    for gene in TARGET_GENES:

        if gene not in sequences_by_gene or set(sequences_by_gene[gene]) != set(SPECIES_ORDER):
            raise ValueError(
                f"Missing extracted sequences for {gene}")

    # ========================================================
    # 7. EXPORT FASTA FILES
    # ========================================================

    for gene in TARGET_GENES:

        records = [
            SeqRecord(
                sequences_by_gene[gene][species],
                id=f"{gene}_{species}",
                description=""
            )
            for species in SPECIES_ORDER
        ]

        output_file = OUTPUT_DIR / f"{gene}.fasta"

        SeqIO.write(
            records,
            output_file,
            "fasta"
        )

        print(f"Saved: {output_file.name}")

    # ========================================================
    # 8. SEQUENCE LENGTH AND QUALITY CONTROL
    # ========================================================

    quality_data = []

    for gene in TARGET_GENES:

        for species in SPECIES_ORDER:

            sequence = str(
                sequences_by_gene[gene][species]
            ).upper()
            length = len(sequence)

            gc_content = (
                (sequence.count("G") + sequence.count("C"))
                / length * 100
                if length > 0
                else None
            )

            quality_data.append({
                "Gene": gene,
                "Species": species,
                "Length (bp)": length,
                "Ambiguous bases": sum(
                    base not in "ATGC"
                    for base in sequence
                ),
                "GC content (%)": (
                    round(gc_content, 2)
                    if gc_content is not None
                    else None
            ),
            })

    quality_df = pd.DataFrame(quality_data)

    length_df = quality_df[["Gene", "Species", "Length (bp)"]]

    length_df.to_csv(
        RESULTS_DIR / "upstream_sequence_lengths.csv",
        index=False
    )

    quality_df.to_csv(
        RESULTS_DIR / "upstream_sequence_quality.csv",
        index=False
    )

    print("\nSequence lengths:")
    print(length_df.pivot(
        index="Gene",
        columns="Species",
        values="Length (bp)"
    ).to_string())

    print("\nSequence quality control:")
    print(quality_df.to_string(index=False))

    print("\nUpstream extraction completed successfully.")

finally:

    for genome in genome_indexes.values():
        genome.close()
