###############################################################################
# Script: 02-Putative_haplotypes_NCBI.R
#
# Summary:
#   This script processes long-read sequencing data to characterize sequence
#   variants and mutation patterns across samples.
#
#   It will:
#
#   1) Read and merge per-sequence tables from all samples.
#
#   2) Collapse identical sequences across samples and generate a table of
#      unique sequences with their counts in each sample.
#
#   3) Aggregate sequences according to their mutation pattern:
#      mismatches (mm), deletions (del), insertions (ins),
#      mismatch base changes (mm_base_change), and inserted bases (ins_base).
#
#   4) Estimate the proportion of inoculated and mutated sequences per sample
#      and generate a stacked bar plot comparing both sequence classes.
#
###############################################################################

suppressPackageStartupMessages({
  library(tidyr)
  library(dplyr)
  library(purrr)
  library(stringr)
  library(scales)
})

# Expand a comma-separated position column (mm/del/ins) into one row per position
expand_positions <- function(df, column_name, mutation_type, paired_column = NULL) {
  
  if (!is.null(paired_column)) {
    df %>%
      mutate(
        !!column_name := ifelse(.data[[column_name]] == "", NA, .data[[column_name]]),
        !!paired_column := ifelse(.data[[paired_column]] == "", NA, .data[[paired_column]])
      ) %>%
      tidyr::separate_rows(
        dplyr::all_of(c(column_name, paired_column)),
        sep = ","
      ) %>%
      mutate(
        Position = as.integer(.data[[column_name]]),
        type = mutation_type
      ) %>%
      dplyr::select(-dplyr::all_of(column_name))
    
  } else {
    df %>%
      mutate(
        !!column_name := ifelse(.data[[column_name]] == "", NA, .data[[column_name]])
      ) %>%
      tidyr::separate_rows(
        dplyr::all_of(column_name),
        sep = ","
      ) %>%
      mutate(
        Position = as.integer(.data[[column_name]]),
        type = mutation_type
      ) %>%
      dplyr::select(-dplyr::all_of(column_name))
  }
}

###############################################################################
# Main
###############################################################################

path_in <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/08-NCBI_align/02-Coverage_mm/Forward_only"
path_out <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/08-NCBI_align/03-Putative_haplotypes"

dir.create(path_out)

# Input files (inside each folder)
long_seq_dir <- file.path(path_in, "00-Number_bases")

# Load long-read per-sequence table

tsv_files <- list.files(long_seq_dir, pattern = "\\.tsv$", full.names = TRUE)

###############################################################################
# Sequences tables
###############################################################################

long_seq_table_paths <- do.call(rbind, lapply(tsv_files, function(f) {
  df <- read.table(f, sep ="\t", header=TRUE, stringsAsFactors = FALSE)
  sample_name <- sub("_number_bases\\.tsv$", "", basename(f))
  df$Sample <- sample_name
  df}))

long_seq_table_wide <- long_seq_table_paths %>%
  mutate(value = 1) %>%
  pivot_wider(
    names_from = Sample,
    values_from = value,
    values_fill = 0
  )

long_seq_table <- long_seq_table_wide %>%
  group_by(Sequence) %>%
  summarise(
    SeqID = paste(SeqID, collapse = ";"),
    Strand = dplyr::first(Strand),
    length = dplyr::first(length),
    mm = dplyr::first(mm),
    del = dplyr::first(del),
    ins = dplyr::first(ins),
    mm_base_change = dplyr::first(mm_base_change),
    ins_base = dplyr::first(ins_base),
    HSVd_ncbi  = sum(HSVd_ncbi),
    .groups = "drop"
  )

# Aggregate sequences by mutation pattern
sample_columns <- c(
  "HSVd_ncbi")

grouped_mutation_patterns <- long_seq_table %>%
  group_by(mm, del, ins, mm_base_change,ins_base,Strand) %>%
  summarise(
    SeqID = paste(SeqID, collapse = ";"),
    HSVd_ncbi  = sum(HSVd_ncbi),
    .groups = "drop"
  )

# Save grouped_mutation_patterns (counts)
write.table(
  long_seq_table,
  file = file.path(path_out, "Unique_sequences_longread.tsv"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE
)

# Save grouped_mutation_patterns (counts)
write.table(
  grouped_mutation_patterns,
  file = file.path(path_out, "Unique_changes_longread.tsv"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE
)

# Save grouped_mutation_patterns (per-sample proportions)
grouped_mutation_patterns_prop <- grouped_mutation_patterns %>%
  mutate(
    across(
      all_of(sample_columns),
      ~ .x / sum(.x, na.rm = TRUE)
    )
  )

write.table(
  grouped_mutation_patterns_prop,
  file = file.path(path_out, "Unique_changes_longread_prop.tsv"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE
)

################################################################################
# Merge libraries rnasa
################################################################################
ncbi_viroid <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/08-NCBI_align/03-Putative_haplotypes/Unique_changes_longread.tsv", sep = "\t",header = TRUE)
rnasa_viroid <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/02-Putative_haplotypes/Unique_changes_longread_rnase.tsv", sep = "\t",header = TRUE)

cols_join <- c("mm", "del", "ins", "mm_base_change","ins_base")
cols_remove <- c("Strand", "SeqID")

ncbi_clean <- ncbi_viroid %>%
  dplyr::select(-all_of(cols_remove))

rnasa_clean <- rnasa_viroid %>%
  dplyr::select(-all_of(cols_remove))

merged_table <- inner_join(ncbi_clean, rnasa_clean, by = cols_join)

# Guardar tabla
write.table(merged_table,
            paste0(path_out,"/NCBI_rnase_merge_table.tsv"),
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

