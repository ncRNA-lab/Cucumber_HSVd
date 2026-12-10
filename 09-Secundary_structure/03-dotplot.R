############################### plot with Energy ###############################
library(dplyr)
library(ggplot2)
library(tidyr)
library(readr)
library(plotly)
library(htmlwidgets)
library(readxl)
library(stringr)
library(patchwork)
library(moments)
############################### Load energy table ###############################
energy_table <- read.table(
    "/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/03-Free_energy/Quasispecies_free_energy.txt",
  sep = "\t", header = TRUE
)
equivalence_table <- read.table(
  "/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/01-RNAse_sequences/id_change_correspondence.tsv", 
  sep = "\t", header = TRUE)
nodes <- read_tsv("/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/nodes.tsv")
dupled <- read_xlsx("/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/HSVd_positions_huecos.xlsx")
dupled_list <- list(
  "5nt" = dupled[, c("pos5", "index")],
  "3nt" = dupled[, c("pos3", "index")]
)


output_dir <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/04-Dotplots" 
dir.create(output_dir)

nodes <- nodes[,c("IDs","complexity")]
energy_table_fil <- energy_table[,c("ID","ENSEMBLE","DIVERSITY","MEA_ACC","MFE")]
Union_energy <- merge(equivalence_table, energy_table_fil, by.x = "SeqID", by.y ="ID")
Union_energy_compl <- merge(Union_energy, nodes, by.x = "change_id", by.y ="IDs")

samples <- c("HED1", "HED2", "HEE1", "HEE4", "HEF3", "HEF4")

Union_energy_exp <- Union_energy_compl %>%
  mutate(
    total_counts = rowSums(across(all_of(samples))),
    sample_counts = paste0(
      "HED1:", HED1,
      ";HED2:", HED2,
      ";HEE1:", HEE1,
      ";HEE4:", HEE4,
      ";HEF3:", HEF3,
      ";HEF4:", HEF4
    )
  ) %>%
  select(-all_of(samples)) %>%
  distinct()

write.table(Union_energy_exp,paste0(output_dir,"/2D_info_abundance.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)
############################### Wild-type values ###############################
wt <- Union_energy_exp[Union_energy_exp$change_id == "||", ]
wt_div  <- unique(wt$DIVERSITY)
wt_mea  <- unique(wt$MEA_ACC)
wt_ensemble <- unique(wt$ENSEMBLE)
wt_mfe <- unique(wt$MFE)

Union_energy_exp_wo_master <- Union_energy_exp[Union_energy_exp$change_id != "||",]

Union_energy_exp_wo_master <- Union_energy_exp_wo_master %>%
  mutate(
    change_cat = case_when(
      complexity == 1 ~ "1",
      complexity == 2 ~ "2",
      complexity == 3 ~ "3",
      complexity == 4 ~ "4",
      complexity == 5 ~ "5",
      complexity > 5  ~ ">5",
      TRUE ~ NA_character_
    )
  )

colores_mut <- c(
  "1"  = "#440154",
  "2"  = "#365C8D",
  "3"  = "#1FA187",
  "4"  = "#4CC26C",
  "5"  = "#A0DA39",
  ">5" = "#FDE725"
)

Union_energy_exp_wo_master$change_cat <- factor(Union_energy_exp_wo_master$change_cat,levels = c("1","2","3","4","5",">5"))

p <- ggplot(
  Union_energy_exp_wo_master,
  aes(
    x = DIVERSITY,
    y = ENSEMBLE,
    color = change_cat,
    text = paste0(
      "change_id: ", change_id,
      "<br>sample_counts: ", sample_counts,
      "<br>total_counts: ", total_counts,
      "<br>DIVERSITY: ", DIVERSITY,
      "<br>MEA_ACC: ", ENSEMBLE
    )
  )
) +
  geom_point(shape = 1) +
  scale_color_manual(values = colores_mut) +
  geom_vline(xintercept = wt_div, linetype = "dashed", colour = "red") +
  geom_hline(yintercept = wt_ensemble, linetype = "dashed", colour = "red") +
  theme_minimal()

ggsave(
  filename =  paste0(output_dir,"/dotplot_general.svg"),
  plot = p,
  device = "svg",
  width = 8,
  height = 6,
  units = "in"
)

g <- ggplotly(p, tooltip = "text")
saveWidget(g, file = paste0(output_dir,"/dotplot_general.html"), selfcontained = TRUE)

p_mfe <- ggplot(
  Union_energy_exp_wo_master,
  aes(
    x = DIVERSITY,
    y = MFE,
    color = change_cat,
    text = paste0(
      "change_id: ", change_id,
      "<br>sample_counts: ", sample_counts,
      "<br>total_counts: ", total_counts,
      "<br>DIVERSITY: ", DIVERSITY,
      "<br>MFE: ", MFE
    )
  )
) +
  geom_point(shape = 1) +
  scale_color_manual(values = colores_mut) +
  geom_vline(xintercept = wt_div, linetype = "dashed", colour = "red") +
  geom_hline(yintercept = wt_mfe, linetype = "dashed", colour = "red") +
  theme_minimal()

ggsave(
  filename =  paste0(output_dir,"/dotplot_mfe.svg"),
  plot = p_mfe,
  device = "svg",
  width = 8,
  height = 6,
  units = "in"
)

g_mfe <- ggplotly(p_mfe, tooltip = "text")
saveWidget(g_mfe, file = paste0(output_dir,"/dotplot_mfe.html"), selfcontained = TRUE)


############################### mut 1 ##########################################
Union_energy_exp_mut1 <- Union_energy_exp_wo_master[Union_energy_exp_wo_master$change_cat == "1",] 
Union_energy_exp_mut1_complete <- Union_energy_exp_mut1 %>%
  mutate(
    mm = sub("\\|.*", "", change_id)
  ) %>%
  filter(mm != "") %>%
  mutate(
    base_change = as.factor(str_extract(mm, "[AUGC]>[AUGC]")),
    mm = as.numeric(sub("_.*", "", mm)),
    DIVERSITY = DIVERSITY - wt_div,
    MEA_ACC = MEA_ACC - wt_mea
  ) %>%
  complete(
    mm = 1:297,
    fill = list(DIVERSITY = 0, MEA_ACC = 0)
  ) %>%
  arrange(mm)

write.table(Union_energy_exp_mut1_complete, paste0(output_dir,"/Haplotypes_2D_1mutation.tsv"),sep = "\t", col.names = TRUE,row.names = FALSE)

# colores bases
base_colors <- c(
  "A" = "#654CFF",
  "U" = "#19B2FF",
  "G" = "#CCBFFF",
  "C" = "#A5EDFF"
)

for (frame in names(dupled_list)) {
  
  pos_table <- na.omit(dupled_list[[frame]])
  colname_pos <- colnames(pos_table)[1]
  
  plot_table <- right_join(
    Union_energy_exp_mut1_complete,
    pos_table,
    by = c("mm" = colname_pos)
  ) %>%
    arrange(index)
  
  p_div <- ggplot(
    plot_table,
    aes(
      x = factor(mm),
      y = DIVERSITY,
      color = base_change
    )
  ) +
    
    geom_point(size = 2) +
    
    geom_hline(
      yintercept = 0,
      colour = "black",
      linewidth = 0.5
    ) +
    
    scale_color_manual(values = base_colors, na.value = "black") +
    
    scale_x_discrete(
      breaks = function(x) x[seq(1, length(x), by = 5)]
    ) +
    
    theme_minimal() +
    
    labs(
      x = "Position",
      y = "DIVERSITY relative to WT",
      color = "Mutated base",
      title = paste0("DIVERSITY - ", frame)
    ) +
    
    theme(
      axis.text.x = element_text(
        angle = 90,
        vjust = 0.5
      )
    )
    ggsave(
    paste0("/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/04-Dotplots/DIVERSITY_mut1_", frame, ".svg"),
    p_div,
    width = 20, height = 5, dpi = 300, bg = "white")
}

########################## density plots #######################################
Union_long_energy_density <- Union_energy_exp_wo_master %>%
  mutate(
    MEA_ACC_rel = MEA_ACC - wt_mea,
    DIVERSITY_rel = DIVERSITY - wt_div,
    MFE_rel = (-MFE) - (-wt_mfe)
  ) %>%
  select(change_id, total_counts, change_cat, MEA_ACC_rel, DIVERSITY_rel,MFE_rel) %>%
  pivot_longer(
    cols = c(MEA_ACC_rel, DIVERSITY_rel,MFE_rel),
    names_to = "Type",
    values_to = "Relative_value"
  ) %>%
  mutate(
    Type = recode(
      Type,
      MEA_ACC_rel = "MEA_ACC",
      DIVERSITY_rel = "DIVERSITY",
      MFE_rel = "MFE"
    )
  )

df_plot <- Union_long_energy_density

df_plot$change_cat <- factor(
  df_plot$change_cat,
  levels = c("1","2","3","4","5",">5")
)

facet_labels <- df_plot %>%
  group_by(change_cat) %>%
  summarise(n_seq = n()/2) %>%  
  mutate(label = paste0("mut_bin = ", change_cat, "\nN = ", n_seq))

lab_vector <- setNames(facet_labels$label, facet_labels$change_cat)

# Accumulation
labels_n <- df_plot %>%
  distinct(change_id, .keep_all = TRUE) %>%
  group_by(change_cat) %>%
  summarise(n = sum(total_counts), .groups = "drop")

label_pos <- df_plot %>%
  group_by(change_cat) %>%
  summarise(
    x = min(Relative_value, na.rm = TRUE),
    y = Inf,
    n_unique = n_distinct(change_id),
    .groups = "drop"
  ) %>%
  left_join(labels_n, by = "change_cat") 

lab_mut <- function(x) {
  ifelse(
    x == 1,
    paste0(x, " MUTATION"),
    paste0(x, " MUTATIONS")
  )
}

p_normal <- ggplot(df_plot, aes(x = Relative_value, fill = Type)) +
  
  geom_density(
    data = df_plot %>% filter(Type ==  "DIVERSITY"),
    aes(y = after_stat(density)),
    alpha = 0.4
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "black"
  ) +
  
  geom_text(
    data = label_pos,
    aes(x = x, y = y, label = paste0("N = ",n_unique)),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.2,
    size = 3
  ) +
  
  facet_wrap(
    ~ change_cat,
    ncol = 1,
    labeller = labeller(change_cat = lab_mut)
  )+
  scale_y_continuous(labels = abs) +
  
  theme_minimal() +
  
  scale_fill_manual(values = c("DIVERSITY" = "#4682B4"))+
  
  labs(
    title = "Unique sequences",
    x = "ED relative value",
    y = "Density"
  )

p_accum <- ggplot(df_plot, aes(x = Relative_value, fill = Type)) +
  
  geom_density(
    data = df_plot %>% filter(Type == "DIVERSITY"),
    aes(
      y = after_stat(density),
      weight = total_counts
    ),
    alpha = 0.4
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "black"
  ) +
  
  geom_text(
    data = label_pos,
    aes(x = x, y = y, label = paste0("N = ",n)),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.2,
    size = 3
  ) +
  
  facet_wrap(
    ~ change_cat,
    ncol = 1,
    labeller = labeller(change_cat = lab_mut)
  ) +
  
  scale_y_continuous(labels = abs) +
  
  theme_minimal() +
  
  scale_fill_manual(values = c("DIVERSITY" = "#4682B4"))+
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  ) +
  
  labs(
    title = "Accumulation",
    x = "ED relative value",
  )

density_combined <- p_normal + p_accum +
  plot_layout(guides = "collect") &
  theme(legend.position = "none")

ggsave(
  filename = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/04-Dotplots/Density_2D_accumulation.svg",
  plot = density_combined,
  width = 8,
  height = 8,
  dpi = 300,
  bg = "white"
)

###############################################################################
# Analysis: Additive and non-additive effects on ensemble diversity
###############################################################################

out_dir <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/05-GAM/01-Haplotypes"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# =========================
# Prepare haplotype table
# =========================

data <- Union_energy_exp %>%
  mutate(
    mutations = str_remove_all(names, "\\[|\\]"),
    n_mutations = if_else(
      mutations == "",
      0L,
      str_count(mutations, ";") + 1L
    )
  )

# =========================
# Reference ensemble diversity
# =========================

div_ref <- data %>%
  filter(n_mutations == 0) %>%
  pull(DIVERSITY) %>%
  mean()

cat("Reference ensemble diversity:", div_ref, "\n")

# =========================
# Individual mutation effects
# =========================

single_mutations <- data %>%
  filter(n_mutations == 1) %>%
  group_by(mutations) %>%
  summarise(
    diversity_single = mean(DIVERSITY),
    delta_single = diversity_single - div_ref,
    .groups = "drop"
  )

# =========================
# Multiple mutation haplotypes
# =========================

multi_mutations <- data %>%
  filter(n_mutations > 1) %>%
  separate_rows(mutations, sep = ";") %>%
  left_join(single_mutations, by = "mutations")

# =========================
# Observed and expected effects
# =========================

results <- multi_mutations %>%
  group_by(
    change_id, SeqID, names, DIVERSITY,
    total_counts, n_mutations
  ) %>%
  summarise(
    n_found = sum(!is.na(delta_single)),
    sum_delta = sum(delta_single, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  # Retain haplotypes with all individual mutation effects available
  filter(n_found == n_mutations) %>%
  
  mutate(
    delta_observed = DIVERSITY - div_ref,
    delta_expected = sum_delta,
    difference = delta_observed - delta_expected,
    
    # Absolute observed-to-expected effect ratio
    ratio = if_else(
      abs(delta_expected) > 1e-8,
      abs(delta_observed / delta_expected),
      NA_real_
    )
  )

cat("Number of eligible haplotypes:", nrow(results), "\n")

# =========================
# Identify outliers
# =========================

results_outliers <- results %>%
  filter(is.finite(ratio)) %>%
  mutate(
    mutation_group = factor(
      if_else(n_mutations > 5, ">5", as.character(n_mutations)),
      levels = c("2", "3", "4", "5", ">5")
    )
  ) %>%
  group_by(mutation_group) %>%
  mutate(
    Q1 = quantile(ratio, 0.25),
    Q3 = quantile(ratio, 0.75),
    IQR = Q3 - Q1,
    lower_limit = Q1 - 1.5 * IQR,
    upper_limit = Q3 + 1.5 * IQR,
    outlier = ratio < lower_limit | ratio > upper_limit
  ) %>%
  ungroup()

# =========================
# Extract outlier haplotypes
# =========================

outliers <- results_outliers %>%
  filter(outlier) %>%
  select(
    change_id,
    names,
    n_mutations,
    total_counts,
    delta_observed,
    delta_expected,
    ratio,
    lower_limit,
    upper_limit
  ) %>%
  arrange(n_mutations, ratio)

# =========================
# Summarise outliers
# =========================

summary_outliers <- results_outliers %>%
  group_by(mutation_group) %>%
  summarise(
    n_total = n(),
    n_outliers = sum(outlier),
    n_retained = sum(!outlier),
    percentage_outliers = 100 * n_outliers / n_total,
    .groups = "drop"
  )

print(summary_outliers)

cat("Total number of outliers:", nrow(outliers), "\n")

# =========================
# Plot ratio distributions
# =========================

# Exclude outliers for visualisation only
p <- ggplot(
  results_outliers %>% filter(!outlier),
  aes(
    x = ratio,
    y = mutation_group,
    fill = mutation_group
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    colour = "red"
  ) +
  geom_violin(
    alpha = 0.5,
    scale = "width",
    trim = TRUE
  ) +
  geom_boxplot(
    width = 0.15,
    fill = "white",
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0,
    height = 0.1,
    size = 0.8,
    alpha = 0.4
  ) +
  geom_text(
    data = summary_outliers,
    aes(
      x = Inf,
      y = mutation_group,
      label = paste0(
        "n = ", n_retained,
        "\nOutliers = ", n_outliers
      )
    ),
    inherit.aes = FALSE,
    hjust = 1.1,
    vjust = -0.5,
    size = 3
  ) +
  scale_fill_manual(values = colores_mut) +
  scale_y_discrete(limits = rev) +
  labs(
    x = "Absolute observed / expected diversity change",
    y = "Number of mutations"
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  )

print(p)

# =========================
# Save plot
# =========================

ggsave(
  filename = file.path(out_dir, "Diversity_ratio_distribution.svg"),
  plot = p,
  device = grDevices::svg,
  width = 8,
  height = 5,
  units = "in"
)


# =========================
# Descriptive statistics
# =========================

calculate_statistics <- function(df) {
  
  df %>%
    filter(is.finite(ratio)) %>%
    group_by(mutation_group) %>%
    filter(n() >= 3) %>%
    summarise(
      
      # Sample size
      N = n(),
      
      # Central tendency
      Mean = mean(ratio),
      Median = median(ratio),
      
      # Dispersion
      SD = sd(ratio),
      SE = SD / sqrt(N),
      
      # 95% confidence interval of the mean
      CI95_lower = Mean - qt(0.975, df = N - 1) * SE,
      CI95_upper = Mean + qt(0.975, df = N - 1) * SE,
      
      # Quantiles
      Min = min(ratio),
      Q05 = quantile(ratio, 0.05),
      Q1 = quantile(ratio, 0.25),
      Q3 = quantile(ratio, 0.75),
      Q95 = quantile(ratio, 0.95),
      Max = max(ratio),
      IQR = Q3 - Q1,
      
      # Unadjusted sample skewness (g1)
      g1 = if (SD > 0) {
        moments::skewness(ratio)
      } else {
        NA_real_
      },
      
      # Unadjusted sample excess kurtosis (g2)
      g2 = if (SD > 0) {
        moments::kurtosis(ratio) - 3
      } else {
        NA_real_
      },
      
      # Adjusted sample skewness (G1)
      Skewness = sqrt(N * (N - 1)) / (N - 2) * g1,
      
      # Adjusted sample excess kurtosis (G2)
      Excess_Kurtosis = if (N >= 4) {
        ((N - 1) / ((N - 2) * (N - 3))) *
          ((N + 1) * g2 + 6)
      } else {
        NA_real_
      },
      
      # Standard error of adjusted skewness
      SE_Skewness = sqrt(
        (6 * N * (N - 1)) /
          ((N - 2) * (N + 1) * (N + 3))
      ),
      
      # Standard error of adjusted excess kurtosis
      SE_Excess_Kurtosis = if (N >= 4) {
        sqrt(
          (24 * N * (N - 1)^2) /
            ((N - 2) * (N - 3) * (N + 3) * (N + 5))
        )
      } else {
        NA_real_
      },
      
      # Z-statistics
      Z_Skewness = Skewness / SE_Skewness,
      Z_Excess_Kurtosis = Excess_Kurtosis / SE_Excess_Kurtosis,
      
      # Two-sided p-values
      p_Skewness = 2 * pnorm(-abs(Z_Skewness)),
      p_Excess_Kurtosis = 2 * pnorm(-abs(Z_Excess_Kurtosis)),
      
      .groups = "drop"
      
    ) %>%
    select(-g1, -g2)
}
# =========================
# Statistics including outliers
# =========================

statistics_all <- calculate_statistics(results_outliers)

# =========================
# Statistics excluding outliers
# =========================

statistics_filtered <- calculate_statistics(
  results_outliers %>% filter(!outlier)
)
# =========================
# Save statistical tables
# =========================

write.table(
  statistics_all,
  file = file.path(out_dir, "Diversity_ratio_statistics_all.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  statistics_filtered,
  file = file.path(out_dir, "Diversity_ratio_statistics_filtered.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)



