#!/bin/bash
set -euo pipefail

###############################################################################
# Pipeline: Extract sequence IDs using R and filter SAM and FASTQ files
#
# Description:
# This script performs the following steps:
#   1. Runs an R script to extract RNAse sequence IDs from a TSV table.
#   2. Merges multiple SAM files into a single file.
#   3. Merges multiple FASTQ files into a single file.
#   4. Filters SAM and FASTQ files to retain only reads whose IDs are present
#      in the RNAse list.
#   5. Reframe sequences with a python script
###############################################################################

# =========================
# Input paths
# =========================
TABLE="/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/02-Putative_haplotypes/Unique_changes_longread_rnase.tsv"
NAMES="/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/correspondence_names.tsv"
SAM_DIR="/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/01-Sam_files"
FASTQ_DIR="/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/02-Aligned_sequences"
REFERENCE_FASTA="/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/Genome_viroid/HSVd_reference_forward.fasta"

PYTHON_SCRIPT="/home/marnuesa/Documentos/Cucumber_HSVd/Scripts/09-Secundary_structure/Reframe_sequences.py"

# =========================
# Output paths
# =========================
OUTDIR="/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/01-RNAse_sequences"
REFRAME_DIR="/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/02-Reframe_fasta"

mkdir -p "$OUTDIR"
mkdir -p "$REFRAME_DIR"

IDS="$OUTDIR/RNAse_ids.txt"
ALL_SAM="$OUTDIR/all.sam"
ALL_FASTQ="$OUTDIR/all.fastq"

RNAse_SAM="$OUTDIR/RNAse.sam"
RNAse_FASTQ="$OUTDIR/RNAse.fastq"

# =========================
# Step 1: Extract IDs using R
# =========================
# This R block:
#   - Include name of haplotypes
#   - Cleans SeqID by removing suffix after ';'
#   - Writes the resulting IDs to a file

Rscript - <<EOF
library(dplyr)

table <- read.table("$TABLE", sep = "\t", header = TRUE)
correspondence <- read.table("$NAMES", sep = "\t", header = TRUE)

# Create correspondence column before filtering
combine_changes <- function(pos, base) {
  mapply(function(p, b) {
    if (is.na(p) || p == "") return(p)

    positions <- strsplit(p, ",")[[1]]
    bases <- strsplit(b, ",")[[1]]

    paste(paste0(positions, "_", bases), collapse = ",")
  }, pos, base, USE.NAMES = FALSE)
}

table <- table %>%
  mutate(
    change_id = paste(
      combine_changes(mm, mm_base_change),
      del,
      combine_changes(ins, ins_base),
      sep = "|"
    )
  ) %>%
  mutate(SeqID = sub(";.*", "", SeqID))

table_union <- merge(table, correspondence, by.x="change_id", by.y = "IDs")

# Save only RNAse IDs
write.table(table_union\$SeqID,
  file = "$IDS",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# Save correspondence table: ID and change_id
write.table(table_union %>% select(SeqID, change_id,names,HED1, HED2,HEE1, HEE4, HEF3, HEF4),
  file = "$OUTDIR/id_change_correspondence.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)
EOF

# =========================
# Step 2: Merge SAM files
# =========================
# Keeps header from the first SAM file and appends all alignments
samtools merge -f -O SAM "$ALL_SAM" "$SAM_DIR"/*.sam

# =========================
# Step 3: Merge FASTQ files
# =========================
cat "$FASTQ_DIR"/*.fastq > "$ALL_FASTQ"

# =========================
# Step 4: Filter SAM file
# =========================
# Retains:
#   - Header lines
#   - Alignments whose read ID is in the ID list

awk '
  NR==FNR {ids[$1]; next}
  /^@/ {print; next}
  ($1 in ids) {print}
' "$IDS" "$ALL_SAM" > "$RNAse_SAM"

# =========================
# Step 5: Filter FASTQ file
# =========================
# Uses seqkit (recommended for accuracy and speed)

seqkit grep -f "$IDS" "$ALL_FASTQ" > "$RNAse_FASTQ"

# =========================
# Step 6: Reframe RNAse sequences using Python
# =========================
# Uses:
#   - RNAse SAM file
#   - RNAse FASTQ file
#   - HSVd reference sequence
#   - Output directory

echo "Reframing RNAse sequences..."

python3 "$PYTHON_SCRIPT" \
    "$RNAse_SAM" \
    "$RNAse_FASTQ" \
    "$REFERENCE_FASTA" \
    "$REFRAME_DIR"

echo "Reframing completed successfully."