#!/bin/bash

set -euo pipefail

###############################################################################
# Pipeline: Generalized Additive Model for RNA structural properties
#
# Description:
#   1. Activates the R_GAM Conda environment.
#   2. Defines input and output paths.
#   3. Runs an R script to fit a Gaussian location-scale GAM.
#   4. Saves model summaries, statistical results and diagnostic plots.
###############################################################################

# =========================
# Input paths
# =========================

INPUT_TABLE="/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/04-Dotplots/Haplotypes_2D_1mutation.tsv"

R_SCRIPT="/home/marnuesa/Documentos/Cucumber_HSVd/Scripts/09-Secundary_structure/Fit_GAM.R"

OUT_DIR="/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/05-GAM"

# =========================
# Model parameters
# =========================

RESPONSE="DIVERSITY"

K_MEAN=25
K_SCALE=10


# =========================
# Activate Conda environment
# =========================

source "$(conda info --base)/etc/profile.d/conda.sh"

conda activate R_GAM

# =========================
# Run GAM analysis
# =========================

Rscript "$R_SCRIPT" \
    "$INPUT_TABLE" \
    "$OUT_DIR" \
    "$RESPONSE" \
    "$K_MEAN" \
    "$K_SCALE"

# =========================
# Deactivate environment
# =========================

conda deactivate

echo "GAM analysis completed successfully."