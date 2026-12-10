###############################################################################
# Script: RNase_treatment_comparison.R
#
# Summary:
#   This script compares RNase-treated and untreated sequencing libraries to
#   evaluate differences in library composition and viroid mutation profiles.
#
#   It will:
#
#   1) Compare global library characteristics between RNase-treated and
#      untreated samples by calculating log2 fold changes for:
#      - Number of linear transcripts
#      - Number of viroid-derived sequences
#      - Number of negative-strand viroid sequences
#
#   2) Characterize global nucleotide substitution patterns for RNase-treated
#      and untreated samples
#
#   3) Compare mutation frequencies across viroid genomic positions between
#      RNase-treated and untreated samples
#
#   4) Test for treatment-dependent differences in mutation frequency at each
#      genomic position:
#      - Fit a generalized linear model (GLM) for each position
#      - Identify genomic positions showing statistically significant
#        differences between treatments
###############################################################################
###############################################################################
# Libraries
###############################################################################
library(dplyr)
library(tidyr)
library(ggplot2)
library(readxl)
library(purrr)
library(stringr)

###############################################################################
# Functions
###############################################################################
fit_one_feature <- function(feature_data) {
  
  # Keep only rows with valid coverage
  feature_data <- feature_data %>% filter(coverage > 0)
  
  # Both treatments must be present
  if (length(unique(feature_data$treatment)) != 2) {
    return(data.frame(
      Position = unique(feature_data$Position)[1],
      type = unique(feature_data$type)[1],
      base_change = unique(feature_data$base_change)[1],
      n_rows = nrow(feature_data),
      n_samples = dplyr::n_distinct(feature_data$sample),
      method = NA_character_,
      p_value = NA_real_,
      effect_logodds = NA_real_,
      mean_prop_group1 = NA_real_,
      mean_prop_group2 = NA_real_,
      diff_prop = NA_real_,
      overdispersion = NA_real_,
      separation_flag = NA,
      stringsAsFactors = FALSE
    ))
  }
  
  # Treatment labels
  treatment_levels <- levels(droplevels(feature_data$treatment))
  if (length(treatment_levels) != 2) {
    treatment_levels <- unique(as.character(feature_data$treatment))
  }
  
  # =========================
  # Detect separation (key addition)
  # =========================
  
  # Sum of mutations per treatment
  mut_by_trt <- feature_data %>%
    group_by(treatment) %>%
    summarise(total_mut = sum(mut_count), .groups = "drop")
  
  # Separation if one group has 0 mutations and the other > 0
  separation_flag <- any(mut_by_trt$total_mut == 0) && any(mut_by_trt$total_mut > 0)
  
  # =========================
  # Mean observed proportion
  # =========================
  
  mean_proportions <- feature_data %>%
    group_by(treatment) %>%
    summarise(mean_prop = mean(prop_obs, na.rm = TRUE), .groups = "drop")
  
  mean_prop_group1 <- mean_proportions$mean_prop[mean_proportions$treatment == treatment_levels[1]]
  mean_prop_group2 <- mean_proportions$mean_prop[mean_proportions$treatment == treatment_levels[2]]
  
  if (length(mean_prop_group1) == 0) mean_prop_group1 <- NA_real_
  if (length(mean_prop_group2) == 0) mean_prop_group2 <- NA_real_
  
  # Binomial GLM
  binomial_model <- tryCatch(
    glm(
      cbind(mut_count, no_mut_count) ~ treatment,
      family = binomial,
      data = feature_data
    ),
    error = function(e) NULL
  )
  
  if (is.null(binomial_model)) {
    return(data.frame(
      Position = unique(feature_data$Position)[1],
      type = unique(feature_data$type)[1],
      base_change = unique(feature_data$base_change)[1],
      n_rows = nrow(feature_data),
      n_samples = dplyr::n_distinct(feature_data$sample),
      method = NA_character_,
      p_value = NA_real_,
      effect_logodds = NA_real_,
      mean_prop_group1 = mean_prop_group1,
      mean_prop_group2 = mean_prop_group2,
      diff_prop = mean_prop_group2 - mean_prop_group1,
      overdispersion = NA_real_,
      separation_flag = separation_flag,
      stringsAsFactors = FALSE
    ))
  }
  
  # Overdispersion
  dispersion_phi <- tryCatch(
    summary(binomial_model)$deviance / summary(binomial_model)$df.residual,
    error = function(e) NA_real_
  )
  
  # Extract coefficient
  coef_table <- summary(binomial_model)$coefficients
  coef_name <- grep("^treatment", rownames(coef_table), value = TRUE)[1]
  
  p_value <- if (!is.na(coef_name)) coef_table[coef_name, "Pr(>|z|)"] else NA_real_
  effect <- if (!is.na(coef_name)) unname(coef(binomial_model)[coef_name]) else NA_real_
  
  data.frame(
    Position = unique(feature_data$Position)[1],
    type = unique(feature_data$type)[1],
    base_change = unique(feature_data$base_change)[1],
    n_rows = nrow(feature_data),
    n_samples = dplyr::n_distinct(feature_data$sample),
    method = "binomial",
    p_value = p_value,
    effect_logodds = effect,
    mean_prop_group1 = mean_prop_group1,
    mean_prop_group2 = mean_prop_group2,
    diff_prop = mean_prop_group2 - mean_prop_group1,
    overdispersion = dispersion_phi,
    separation_flag = separation_flag,
    stringsAsFactors = FALSE
  )
}
###############################################################################
# Path in and read tables
###############################################################################

transcripts_df <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/02-Transcripts_quantification/Salmon_absolute_counts.tsv", sep = "\t", header = TRUE)
viroid_summary_df <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/bowtie2_alignment_long_summary.tsv", sep = "\t", header = TRUE)
clean_read_df <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/clean_reads.tsv", sep = "\t", header = TRUE)

confusion_path <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/01-Coverage_mm_per_sample/02-Confusion_tables/"

path_cov <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/01-Coverage_mm_per_sample/01-Position_counts/"
dupled <- read_xlsx("/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/HSVd_positions_huecos.xlsx")
dupled_list <- list(
  "5nt" = dupled[, c("pos5", "index")],
  "3nt" = dupled[, c("pos3", "index")])
rnase_freq_df <- read.table(
  "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/02-Putative_haplotypes/Expanded_mut_table_prop_rnase.tsv",
  sep = "\t", header = TRUE)
nornase_freq_df <- read.table(
  "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/02-Putative_haplotypes/Expanded_mut_table_prop_nornase.tsv",
  sep = "\t", header = TRUE)
###############################################################################
# Output directories
###############################################################################

out_dir <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/05-RNAse_treatment_comparison"
out_dir_table <- file.path(out_dir,"01-Table")
out_dir_plot <- file.path(out_dir,"02-Plots")

dir.create(out_dir_table,recursive = TRUE)
dir.create(out_dir_plot,recursive = TRUE) 

###############################################################################
# LFC library analysis
###############################################################################

# Prepare viroid summary table
viroid_summary_df <- viroid_summary_df %>%
  mutate(
    Sample = sub("\\.fastq$", "", Sample)
  )

# Prepare transcript count table
transcripts_summary <- transcripts_df %>%
  select(-X) %>%
  summarise(
    across(
      everything(),
      ~ sum(.x, na.rm = TRUE)
    )
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Sample",
    values_to = "number_reads"
  )

# Merge library information and define treatments and pairs
combined_df <- transcripts_summary %>%
  full_join(viroid_summary_df, by = "Sample") %>%
  full_join(clean_read_df, by = "Sample") %>%
  mutate(
    Treatment = case_when(
      grepl("^H", Sample) ~ "RNase+",
      grepl("^L", Sample) ~ "RNase-",
      TRUE ~ NA_character_
    ),
    pair_id = case_when(
      Sample %in% c("HED1", "LHED1") ~ "pair1",
      Sample %in% c("HED2", "LHED2") ~ "pair2",
      TRUE ~ NA_character_
    )
  )

# Calculate library feature percentages
summary_table <- combined_df %>%
  transmute(
    Sample,
    Treatment,
    pair_id,
    `%_transcripts` = (number_reads / Reads) * 100,
    `%_viroid` = (Aligned_reads / Reads) * 100,
    `%_negative_viroid` = (Forward_reads / Aligned_reads) * 100
  )


num_cols <- c(
  "%_transcripts",
  "%_viroid",
  "%_negative_viroid"
)

# Calculate log2 fold change for paired samples
lfc_long <- summary_table %>%
  
  filter(!is.na(pair_id)) %>%
  
  pivot_longer(
    cols = all_of(num_cols),
    names_to = "metric",
    values_to = "value"
  ) %>%
  
  select(
    pair_id,
    Treatment,
    metric,
    value
  ) %>%
  
  pivot_wider(
    names_from = Treatment,
    values_from = value
  ) %>%
  
  mutate(
    log2FC = log2(`RNase+` / `RNase-`)
  )

# Summarize log2 fold change across pairs
lfc_summary <- lfc_long %>%
  group_by(metric) %>%
  summarise(
    mean_log2FC = mean(log2FC, na.rm = TRUE),
    sd_log2FC   = sd(log2FC, na.rm = TRUE),
    .groups = "drop"
  )

# Define metric labels
metric_labels <- c(
  "%_viroid" = "Viroid % (library)",
  "%_transcript" = "Transcript % (library)",
  "%_negative_viroid" = "Negative viroid % (within viroid)"
)

lfc_summary <- lfc_summary %>%
  mutate(metric = factor(metric, levels = num_cols))

# Plot mean log2 fold change and standard deviation
p <- ggplot(lfc_long, aes(x = metric, y = log2FC)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_col(
    data = lfc_summary,
    aes(x = metric, y = mean_log2FC),
    alpha = 0.4,
    width = 0.6,
    inherit.aes = FALSE
  ) +
  geom_errorbar(
    data = lfc_summary,
    aes(
      x = metric,
      ymin = mean_log2FC - sd_log2FC,
      ymax = mean_log2FC + sd_log2FC
    ),
    width = 0.15,
    linewidth = 0.7,
    inherit.aes = FALSE
  ) +
  coord_cartesian(ylim = c(NA, 2)) +
  scale_x_discrete(labels = metric_labels) +
  labs(
    x = NULL,
    y = "log2 fold change (RNase+ / RNase−)",
    title = "Effect of RNase treatment on library features"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    panel.grid.major.x = element_blank()
  )


# Save output tables and plot
write.table(lfc_long, file.path(out_dir_table,"log2FC_by_pair.tsv"),sep = "\t", col.names = TRUE,row.names = FALSE)
write.table(lfc_summary, file.path(out_dir_table,"log2FC_summary_mean_sd.tsv"),sep = "\t", col.names = TRUE,row.names = FALSE)
ggsave(file.path(out_dir_plot,"RNase_log2FC_plot.svg"), p, width = 8, height = 6, dpi = 300, bg ="white")

###############################################################################
# Confusion tables
###############################################################################
confusion_files <- list.files(
  confusion_path,
  pattern = "matrix.tsv",
  full.names = TRUE
)

# ---------------------------------------------------------
# Select only target samples
# ---------------------------------------------------------
selected_samples <- c("LHED1", "LHED2", "HED1", "HED2")

# ---------------------------------------------------------
# Calculate proportions per individual matrix
# ---------------------------------------------------------
proportions_all_samples <- data.frame()

for (file in confusion_files) {
  
  sample_name <- strsplit(basename(file), "_")[[1]][1]
  
  # Keep only selected samples
  if (!sample_name %in% selected_samples) next
  
  ct <- read.table(file, sep = "\t", header = TRUE, row.names = 1)
  ct_mat <- as.matrix(ct)

  # Determine treatment group
  treatment <- case_when(
    grepl("^L", sample_name) ~ "RNase-",
    grepl("^H", sample_name) ~ "RNase+",
    TRUE ~ NA_character_
  )
  
  if (length(treatment) == 0) next
  
  treatment <- treatment[1]
  
  # Remove matches: A->A, C->C, G->G, U->U
  diag(ct_mat) <- 0
  
  total_mut <- sum(ct_mat)
  
  if (total_mut == 0) next
  
  # Proportion of each substitution within this sample
  ct_prop <- ct_mat / total_mut * 100
  
  long_table <- as.data.frame(ct_prop) %>%
    mutate(ref_base = rownames(.)) %>%
    pivot_longer(
      cols = c(A, C, G, U),
      names_to = "query_base",
      values_to = "proportion"
    ) %>%
    filter(ref_base != query_base) %>%
    mutate(
      sample = sample_name,
      treatment = treatment,
      substitution = paste0(ref_base, ">", query_base)
    )
  
  proportions_all_samples <- rbind(proportions_all_samples, long_table)
}

# ---------------------------------------------------------
# Mean and SD per substitution and treatment
# ---------------------------------------------------------
proportion_summary <- proportions_all_samples %>%
  group_by(treatment, ref_base, query_base, substitution) %>%
  summarise(
    mean_proportion = mean(proportion, na.rm = TRUE),
    sd_proportion = sd(proportion, na.rm = TRUE),
    n_samples = n(),
    .groups = "drop"
  )

# ---------------------------------------------------------
# Save table
# ---------------------------------------------------------
write.table(
  proportion_summary,
  file = file.path(out_dir_table, "Confusion_matrix_mean_sd.csv"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE
)

# ---------------------------------------------------------
# Heatmap by treatment
# ---------------------------------------------------------
heat_treatment_df <- proportion_summary %>%
  mutate(
    ref_base   = factor(ref_base, levels = c("A", "C", "G", "U")),
    query_base = factor(query_base, levels = c("A", "C", "G", "U")),
    label = paste0(
      round(mean_proportion, 2),
      "\n± ",
      round(sd_proportion, 2)
    )
  )

p <- ggplot(
  heat_treatment_df,
  aes(x = query_base, y = ref_base, fill = mean_proportion)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = label),
    size = 3,
    color = "black"
  ) +
  facet_wrap(~ treatment) +
  scale_fill_gradient(
    low = "#deebf7",
    high = "#08306b",
    name = "Mean proportion (%)"
  ) +
  labs(
    x = "Mutated base",
    y = "Reference base",
    title = "Substitution spectra by treatment"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

ggsave(
  filename = file.path(out_dir_plot, "Confusion_matrix_by_treatment.svg"),
  plot = p,
  width = 6,
  height = 3,
  bg = "white"
)
ggsave(
  filename = file.path(out_dir_plot, "Confusion_matrix_by_treatment.png"),
  plot = p,
  width = 6,
  height = 3,
  bg = "white"
)

################################################################################
############################### Scatter plot 2x2 ############################
################################################################################
# Calcular proporción por muestra y posición, luego resumir con media y sd
rnase_sum <- rnase_freq_df %>%
  filter(sample %in% c("HED1", "HED2")) %>%
  mutate(prop_obs = ifelse(coverage > 0, mut_count / coverage, NA_real_)) %>%
  group_by(Position,sample) %>%
  summarise(
    prop_obs = sum(prop_obs, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Position) %>%
  summarise(
    mean_prop = mean(prop_obs, na.rm = TRUE),
    sd_prop   = sd(prop_obs, na.rm = TRUE),
    n         = sum(!is.na(prop_obs)),
    .groups = "drop") %>%
  mutate(treatment = "RNase") 

nornase_sum <- nornase_freq_df %>%
  filter(sample %in% c("LHED1", "LHED2")) %>%
  mutate(prop_obs = ifelse(coverage > 0, mut_count / coverage, NA_real_)) %>%
  group_by(Position,sample) %>%
  summarise(
    prop_obs = sum(prop_obs, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Position) %>%
  summarise(
    mean_prop = mean(prop_obs, na.rm = TRUE),
    sd_prop   = sd(prop_obs, na.rm = TRUE),
    n         = sum(!is.na(prop_obs)),
    .groups = "drop")  %>%
  mutate(treatment = "No RNase")

per_position_both <- bind_rows(rnase_sum, nornase_sum)

for (frame in names(dupled_list)) {
  
  table <- na.omit(dupled_list[[frame]])
  
  colname_pos <- as.character(colnames(table[, 1]))
  
  plot_table <- right_join(per_position_both, table, by = c("Position" = colname_pos)) %>%
    complete(
      Position,
      treatment = c("RNase", "No RNase"),
      fill = list(
        mean_prop = 0,
        sd_prop = 0,
        n = 0
      )
    ) %>%
    filter(!is.na(treatment))
  
  colores_tratamiento <- c(
    "RNase" = "#a25fb1",
    "No RNase" = "#ffc654"
  )
  
  p <- ggplot(
    plot_table,
    aes(x = factor(Position), y = mean_prop, color = treatment, group = treatment)
  ) +
    geom_line(alpha = 0.7) +
    geom_point(size = 1.8, alpha = 0.9) +
    geom_errorbar(
      aes(
        ymin = pmax(mean_prop - sd_prop, 0),
        ymax = mean_prop + sd_prop
      ),
      width = 0.2,
      alpha = 0.6
    ) +
    scale_x_discrete(
      breaks = function(x) x[seq(1, length(x), by = 5)]
    ) +
    scale_color_manual(values = colores_tratamiento) +
    theme_minimal() +
    labs(
      x = "Position",
      y = "Mean observed mutation proportion",
      color = "Treatment"
    ) +
    theme(
      axis.text.x = element_text(size = 13, angle = 90, hjust = 1),
      axis.title.x = element_text(size = 15, face = "bold"),
      axis.title.y = element_text(size = 13),
      axis.text.y = element_text(size = 11),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 13)
    )
  
  ggsave(
    paste0(out_dir_plot, "/Boxplot_", frame, "_2x2_treatments.svg"),
    p,
    width = 30, height = 5, dpi = 300, bg = "white"
  )
}

##############################################################################
# Differential pattern
##############################################################################
# Coverage tables (Position counts)
coverage_files <- list.files(
  path_cov,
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

# Combine mutation tables
combined_mutation_table <- rbind(
  rnase_freq_df[rnase_freq_df$sample %in% c("HED1", "HED2"), ],
  nornase_freq_df)

# Sample information
# Keep treatment assigned to each sample
sample_info <- combined_mutation_table %>%
  distinct(sample, treatment)

# Mutation types present in the dataset
# Every Position / type / base_change combination observed
# in at least one sample
mutation_features <- combined_mutation_table %>%
  distinct(Position, type, base_change)

# Create all mutation-feature x sample combinations
complete_table <- tidyr::crossing(
  mutation_features,
  sample_info)

# Add observed mutation counts
analysis_table <- complete_table %>%
  
  # Add mutation counts when they exist
  left_join(
    combined_mutation_table %>%
      select(
        Position,
        type,
        base_change,
        sample,
        mut_count,
      ),
    by = c(
      "Position",
      "type",
      "base_change",
      "sample"
    )
  ) %>%
  
  # Missing mutation combinations mean that the mutation
  # was not observed in that sample
  mutate(
    mut_count = replace_na(mut_count, 0)
  ) %>%
  
  # Add the real coverage for that position/sample
  left_join(
    coverage_all %>%
      select(
        Position,
        sample,
        coverage
      ),
    by = c(
      "Position",
      "sample"
    )
  ) %>%
  mutate(
    treatment = as.factor(treatment),
    sample = as.character(sample),
    no_mut_count = coverage - mut_count,
    prop_obs = mut_count / coverage
  )

# Check impossible counts
if (any(analysis_table$mut_count > analysis_table$coverage, na.rm = TRUE)) {
  stop("Some rows have mut_count > coverage, which is not valid.")
}

# This script expects exactly two treatment groups
if (length(unique(analysis_table$treatment)) != 2) {
  stop("This script expects exactly 2 treatment groups.")
}


# Fit one model per Position/type/base_change
model_results <- analysis_table %>%
  group_by(Position, type, base_change) %>%
  group_split() %>%
  lapply(fit_one_feature) %>%
  bind_rows()

# FDR correction
model_results <- model_results %>%
  mutate(
    FDR = p.adjust(p_value, method = "fdr")
  ) %>%
  arrange(FDR, p_value)

# Rename mean proportion columns
treatment_levels <- levels(analysis_table$treatment)

if (length(treatment_levels) == 2) {
  model_results <- model_results %>%
    rename(
      !!paste0("mean_prop_", treatment_levels[1]) := mean_prop_group1,
      !!paste0("mean_prop_", treatment_levels[2]) := mean_prop_group2
    )
}

write.table(
  model_results,
  file = file.path(out_dir_table, "Differential_pattern.tsv"),
  sep = "\t",
  col.names = TRUE,
  row.names = FALSE,
  quote = FALSE
)

