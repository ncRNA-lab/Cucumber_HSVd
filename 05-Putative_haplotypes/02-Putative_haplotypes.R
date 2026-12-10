###############################################################################
# Script: 02-Putative_haplotypes.R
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
#   4) Calculate the relative abundance of each mutation pattern within
#      each sample.
#
#   5) Estimate the proportion of inoculated and mutated sequences per sample
#      and generate a stacked bar plot comparing both sequence classes.
#
#   6) Calculate global mutation statistics for each sample, including:
#      - Total sequenced bases
#      - Total number of mutation events
#      - Mutation rate
#
#   7) Expand mutation patterns into one row per genomic position and mutation
#      event, preserving the associated base change for mismatches and insertions.
#
#   8) Calculate mutation counts per sample, genomic position, mutation type,
#      and base change.
#
#   9) Combine mutation counts with sequencing coverage to calculate the
#      observed mutation proportion at each genomic position.
#
#   10) Generate separate position-level mutation proportion tables for
#       RNase-treated and non-RNase sample groups.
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

path_in <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/01-Coverage_mm_per_sample"
path_out <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/02-Putative_haplotypes"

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
      HED1  = sum(HED1),
      HED2  = sum(HED2),
      HEE1  = sum(HEE1),
      HEE4  = sum(HEE4),
      HEF3  = sum(HEF3),
      HEF4  = sum(HEF4),
      LHED1 = sum(LHED1),
      LHED2 = sum(LHED2),
      .groups = "drop"
    )
  
# Aggregate sequences by mutation pattern
sample_columns <- c(
    "HED1", "HED2", "HEE1", "HEE4", "HEF3", "HEF4",
    "LHED1", "LHED2")
  
grouped_mutation_patterns <- long_seq_table %>%
    group_by(mm, del, ins, mm_base_change,ins_base,Strand) %>%
    summarise(
      SeqID = paste(SeqID, collapse = ";"),
      HED1  = sum(HED1),
      HED2  = sum(HED2),
      HEE1  = sum(HEE1),
      HEE4  = sum(HEE4),
      HEF3  = sum(HEF3),
      HEF4  = sum(HEF4),
      LHED1 = sum(LHED1),
      LHED2 = sum(LHED2),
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

inoculated_prop <- grouped_mutation_patterns_prop %>%
  
  summarise(
    across(
      all_of(sample_columns),
      ~ max(.x, na.rm = TRUE)
    )
  ) %>%
  
  pivot_longer(
    cols = everything(),
    names_to = "sample",
    values_to = "Inoculated"
  ) %>%
  
  mutate(
    Mutated = 1 - Inoculated
  )

inoculated_prop_long <- inoculated_prop %>%
  pivot_longer(
    cols = c(Inoculated, Mutated),
    names_to = "Sequence_type",
    values_to = "Proportion") %>%
  mutate(
    group = ifelse(
      grepl("^L", sample),
      "L samples",
      "Non-L samples")) %>%
  mutate(
    Sequence_type = factor(
      Sequence_type,
      levels = c("Mutated", "Inoculated")))


p_inoculated <- ggplot(
  inoculated_prop_long,
  aes(
    x = sample,
    y = Proportion,
    fill = Sequence_type
  )
) +
  
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.3
  ) +
  
  scale_fill_manual(
    values = c(
      "Inoculated" = "grey15",
      "Mutated" = "grey70"
    )
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  
  coord_flip() +
  
  facet_wrap(
    ~ group,
    scales = "free_y",
    ncol = 1
  ) +
  
  labs(
    x = "Sample",
    y = "Sequence proportion (%)",
    fill = NULL
  ) +
  
  theme_bw() +
  
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

write.table(inoculated_prop, file.path(path_out,"Inoculated_vs_mutated.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)
ggsave(
  paste0(path_out, "/Figure_inoculated_vs_mutated.svg"),
  plot = p_inoculated,
  width = 8,
  height = 6,
  units = "in",
  bg = "white"
)

###############################################################################
# General mutation tables
###############################################################################
# Compute total bases and total mutations per sample
mm_counts_per_sequence <- ifelse(
    is.na(long_seq_table$mm) | long_seq_table$mm == "",
    0L,
    lengths(strsplit(long_seq_table$mm, ","))
  )
  
ins_counts_per_sequence <- ifelse(
    is.na(long_seq_table$ins) | long_seq_table$ins == "",
    0L,
    lengths(strsplit(long_seq_table$ins, ","))
  )
  
del_counts_per_sequence <- ifelse(
    is.na(long_seq_table$del) | long_seq_table$del == "",
    0L,
    lengths(strsplit(long_seq_table$del, ","))
  )
  
total_mutations_per_sequence <- mm_counts_per_sequence + ins_counts_per_sequence + del_counts_per_sequence
  
mutation_results <- data.frame(
    sample = sample_columns,
    total_bases = sapply(sample_columns, function(samp) {
      sum(long_seq_table[[samp]] * long_seq_table$length, na.rm = TRUE)
    }),
    total_mutations = sapply(sample_columns, function(samp) {
      sum(long_seq_table[[samp]] * total_mutations_per_sequence, na.rm = TRUE)
    })
  ) %>%
    mutate(mutation_rate = total_mutations / total_bases)
  
mean_rate <- mean(mutation_results$mutation_rate, na.rm = TRUE)
  
# Save mutation_results as requested
write.table(mutation_results,
    file = file.path(path_out, "Mutation_mean.tsv"),
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote = FALSE
  )

###############################################################################
# Expanded table
###############################################################################
# Treatment sample sets
samples_list <- list(
  rnase   = c("HED1", "HED2", "HEE1", "HEE4", "HEF3", "HEF4"),
  nornase = c("LHED1", "LHED2")
)

# Coverage tables (Position counts)
coverage_files <- list.files(
  file.path(path_in, "01-Position_counts"),
  full.names = TRUE
)

coverage_all <- coverage_files %>%
  map_df(function(f) {
    fname <- basename(f)
    sample_name <- str_split(fname, "_", simplify = TRUE)[1, 1]
    
    # Assumes CSV. Change to read_tsv if needed.
    df <- read.table(f,sep ="\t",header=TRUE)
    
    df %>% mutate(sample = sample_name)
  })

expanded <- bind_rows(
  expand_positions(grouped_mutation_patterns, "mm",  "mm", paired_column = "mm_base_change"),
  expand_positions(grouped_mutation_patterns, "del", "del"),
  expand_positions(grouped_mutation_patterns, "ins", "ins",paired_column = "ins_base")
) %>%
  filter(!is.na(Position)) %>%
  select(-c(ins,del,mm))

# Total mutation count per sample, position, type and base_change
mut_by_sample_pos <- expanded %>%
    pivot_longer(
      cols = all_of(c("HED1", "HED2", "HEE1", "HEE4", "HEF3", "HEF4","LHED1", "LHED2")),
      names_to = "sample",
      values_to = "seq_count"
    ) %>%
    filter(seq_count > 0) %>%
    mutate(
      count = seq_count,
      base_change = case_when(
        type == "mm"  ~ mm_base_change,
        type == "ins" ~ ins_base,
        TRUE          ~ NA_character_
      )
    ) %>%
    group_by(sample, Position, type, base_change) %>%
    summarise(mut_count = sum(count), .groups = "drop")
  
write.table(
    mut_by_sample_pos,
    file = file.path(path_out,"Expanded_mut_table.tsv"),
    sep = "\t",
    col.names = TRUE,
    row.names = FALSE,
    quote = FALSE
  )

for(treatment in names(samples_list)){
  # Coverage table for this treatment
  coverage_by_treatment <- coverage_all[coverage_all$sample %in% samples_list[[treatment]], ]
  mut_by_sample_pos_treatment <- mut_by_sample_pos[mut_by_sample_pos$sample %in% samples_list[[treatment]], ]
  
  # Join mutations onto the full sample-position-type-base_change grid
  pos_mut <- mut_by_sample_pos_treatment %>%
    left_join(
      coverage_by_treatment,
      by = c("sample", "Position")
    ) %>%
    mutate(
      prop_obs = ifelse(
        coverage > 0,
        mut_count / coverage,
        NA_real_
      ),
      treatment = treatment
    ) %>%
    filter(coverage > 0)
  
  write.table(
    pos_mut,
    file = file.path(path_out,paste0("Expanded_mut_table_prop_",treatment,".tsv")),
    sep = "\t",
    col.names = TRUE,
    row.names = FALSE,
    quote = FALSE
  )
}
