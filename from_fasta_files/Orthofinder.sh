#!/bin/bash
#SBATCH --job-name=bakta_orthofinder
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --qos=general
#SBATCH --output=bakta_orthofinder_%j.out
#SBATCH --error=bakta_orthofinder_%j.err
#SBATCH --mail-user=user_email
#SBATCH --mail-type=ALL

set -euo pipefail

# 1. ACTIVATE CONDA ENVIRONMENT

source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate phylo310

# Confirm software availability
command -v bakta >/dev/null || {
    echo "ERROR: Bakta not found"
    exit 1
}

command -v orthofinder >/dev/null || {
    echo "ERROR: OrthoFinder not found"
    exit 1
}

echo "Bakta version:"
bakta --version

echo "OrthoFinder version:"
orthofinder -h | head -n 3 || true

# 2. CONFIGURE DIRECTORIES

BASE_DIR="$HOME/Genomic_Data"
ASSEMBLY_DIR="$BASE_DIR/assemblies"

WORK_DIR="$BASE_DIR/Comparative_Genomics"

GENOME_DIR="$WORK_DIR/genomes_original"
ANNOTATION_DIR="$WORK_DIR/Bakta_Annotations"
PROTEIN_DIR="$WORK_DIR/proteins_all"

# Bakta light database
BAKTA_DB="$BASE_DIR/databases/db-light"

mkdir -p \
    "$GENOME_DIR" \
    "$ANNOTATION_DIR" \
    "$PROTEIN_DIR"

# Verify Bakta database
if [[ ! -f "$BAKTA_DB/version.json" ]]; then
    echo "ERROR: Bakta light database not found."
    echo "Expected: $BAKTA_DB"
    exit 1
fi

echo "Using Bakta database: $BAKTA_DB"

# 3. SAMPLE INFORMATION

ILLUMINA_SAMPLES=(
    "1597"
    "2310"
    "2402"
    "2403"
)

NANOPORE_SAMPLES=(
    "1279"
    "4793"
    "9357"
    "14064"
)

# 4. ANNOTATION FUNCTION

annotate_genome() {

    SAMPLE="$1"
    PLATFORM="$2"
    INPUT="$3"

    SAMPLE_NAME="${SAMPLE}_${PLATFORM}"

    GENOME="$GENOME_DIR/${SAMPLE_NAME}.fasta"
    SAMPLE_OUT="$ANNOTATION_DIR/$SAMPLE_NAME"

    echo "Processing: $SAMPLE_NAME"

    if [[ ! -s "$INPUT" ]]; then
        echo "ERROR: Missing genome: $INPUT"
        exit 1
    fi

    # Preserve copy of genomic FASTA
    cp "$INPUT" "$GENOME"

    # Run Bakta
    bakta \
        --db "$BAKTA_DB" \
        --threads 8 \
        --prefix "$SAMPLE_NAME" \
        --output "$SAMPLE_OUT" \
        "$GENOME"

    # Identify annotated protein FASTA
    PROTEIN="$SAMPLE_OUT/${SAMPLE_NAME}.faa"

    if [[ ! -s "$PROTEIN" ]]; then
        echo "ERROR: Protein FASTA missing: $PROTEIN"
        exit 1
    fi

    # Collect protein FASTA for OrthoFinder
    cp "$PROTEIN" \
       "$PROTEIN_DIR/${SAMPLE_NAME}.faa"

    echo "Completed: $SAMPLE_NAME"
}

# 5. PROCESS ILLUMINA ASSEMBLIES

echo "Starting Illumina annotations"

for SAMPLE in "${ILLUMINA_SAMPLES[@]}"; do

    INPUT="$ASSEMBLY_DIR/$SAMPLE/contigs.fasta"

    annotate_genome \
        "$SAMPLE" \
        "Illumina" \
        "$INPUT"

done


# 6. PROCESS NANOPORE ASSEMBLIES

echo "Starting Nanopore annotations"

for SAMPLE in "${NANOPORE_SAMPLES[@]}"; do

    INPUT="$ASSEMBLY_DIR/$SAMPLE/assembly.fasta"

    annotate_genome \
        "$SAMPLE" \
        "Nanopore" \
        "$INPUT"

done

# 7. VERIFY PROTEIN FILES

echo "Verifying protein FASTA files"

COUNT=$(find "$PROTEIN_DIR" \
    -maxdepth 1 \
    -type f \
    -name "*.faa" | wc -l)

echo "Protein files found: $COUNT"

if [[ "$COUNT" -ne 8 ]]; then
    echo "ERROR: Expected 8 protein FASTA files."
    exit 1
fi

for FILE in "$PROTEIN_DIR"/*.faa; do

    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Empty protein file: $FILE"
        exit 1
    fi

done

# 8. RUN ORTHOFINDER

echo "Starting OrthoFinder"

orthofinder \
    -f "$PROTEIN_DIR" \
    -t 8 \
    -a 8

# 9. COMPLETION

echo "BAKTA + ORTHOFINDER COMPLETE"

echo "Genome copies: $GENOME_DIR"
echo "Bakta annotations: $ANNOTATION_DIR"
echo "Protein FASTA files: $PROTEIN_DIR"
echo "OrthoFinder results: $PROTEIN_DIR/OrthoFinder"
