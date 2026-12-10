#!/usr/bin/env bash
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pysam

# ==============================================================================
# PATHS
# ==============================================================================

PATH_IN="/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/01-Sam_files"

PATH_OUT="/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/01-Coverage_mm_per_sample"

REF_LENGTH=297


# ==============================================================================
# PYTHON SCRIPT
# ==============================================================================

PYTHON_SCRIPT="/home/marnuesa/Documentos/Cucumber_HSVd/Scripts/05-Putative_haplotypes/Coverage_mm.py"


# ==============================================================================
# CREATE OUTPUT DIRECTORY
# ==============================================================================

mkdir -p "${PATH_OUT}"

# ==============================================================================
# CREATE BAM FILES
# ==============================================================================
for sam_file in "${PATH_IN}"/*.sam; do

    sample=$(basename "${sam_file}" .sam)

    echo "[INFO] Processing ${sample}..."

    # SAM -> sorted BAM
    samtools sort \
        -o "${PATH_IN}/${sample}.sorted.bam" \
        "${sam_file}"

    # Index
    samtools index \
        "${PATH_IN}/${sample}.sorted.bam"

done
# ==============================================================================
# RUN PYTHON SCRIPT
# ==============================================================================

echo "[INFO] Starting haplotypes table analysis..."

python3 "${PYTHON_SCRIPT}" \
    "${PATH_IN}" \
    "${PATH_OUT}" \
    "${REF_LENGTH}"

echo "[INFO] Analysis completed successfully."