#!/bin/bash

# =============================================================================
# Degree distribution fitting using Maximum Likelihood Estimation (MLE)
#
# This script fits different theoretical distributions to a network degree
# distribution and selects the best-fitting model based on the BIC criterion.
#
# Input:  Text file containing a single column of node degrees (no header).
# Output: CSV table containing the MLE results and model selection statistics.
# =============================================================================

# Define paths
PYTHON_SCRIPT="/home/marnuesa/Documentos/Cucumber_HSVd/Scripts/07-Quasispecies_network/Fit_degree.py"
INPUT_PATH="/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph"
OUTPUT="/home/marnuesa/Documentos/Cucumber_HSVd/Results/07-Network_analysis/01-Table"

# Activate Python environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate degree_fit2023

# Extract degree column without header
awk -F '\t' '
    NR == 1 {
        for (i = 1; i <= NF; i++)
            if ($i == "degree") col = i
        if (!col) exit 1
        next
    }
    {print $col}
' "${INPUT_PATH}/nodes.tsv" > "${INPUT_PATH}/Degrees.tsv" || exit 1

# Run degree distribution fitting
python3 "${PYTHON_SCRIPT}" "${INPUT_PATH}/Degrees.tsv" "${OUTPUT}/Fitting_MLE.tsv"

