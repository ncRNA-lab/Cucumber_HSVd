################################### 03-Features_perposition.R #####################
# This script generates several types of plots to visualize the results of sequencing 
# data analysis. The following plots are generated:
#
# 1. Coverage Plot:
#    - A plot displaying the coverage across different positions of the viroid genome.
#    - Shows the absolute counts of aligned sequences at each position.
#
# 2. Transition Plot:
#    - A bar plot showing the absolute counts of transitions (base substitutions) across positions.
#    - The transitions are color-coded based on the type of change (e.g., A->G, C->U).
#
# 3. Transversion Plot:
#    - Similar to the transition plot, but displaying transversions (base substitutions not 
#      following the purine-purine or pyrimidine-pyrimidine rule).
#    - Color-coded by base changes.
#
# 4. Insertion Plot:
#    - A bar plot showing the frequency of insertions (inserted bases) across positions in the viroid genome.
#
# 5. Deletion Plot:
#    - A bar plot showing the frequency of deletions (missing bases) across positions in the viroid genome.
#
# 6. Boxplot - Mutations Summary:
#    - Boxplots for mutation proportions at each position in the viroid genome for each samples.
#
# 7. Regional Mutation Frequency Distribution:
#    - Density plots showing the distribution of mutational frequencies for the
#      different structural regions of the viroid.
#################################################################################

##################################### Libraries ################################
library(stringr)
library(dplyr)
library(tidyr)
library(purrr)
library(viridis)
library(ggplot2)
library(patchwork)
library(readxl)

################################### OUT dirs ###################################
path_cov <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/01-Coverage_mm_per_sample"
path_mm <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/02-Putative_haplotypes"
out_dir <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/03-Features_perposition"
out_dir_table <- file.path(out_dir, "01-Table")
out_dir_plot <- file.path(out_dir, "02-Plot")

dir.create(out_dir_plot, recursive = TRUE)
dir.create(out_dir_table,recursive = TRUE)
################################### FUNCTION ###################################

# Explode a column of positions (mm/ins/del)
explode_pos <- function(df, col_positions, type_label) {
  df %>%
    select(sum_HE, !!sym(col_positions)) %>%
    mutate(pos = str_trim(as.character(.data[[col_positions]]))) %>%
    filter(!is.na(pos), pos != "") %>%
    mutate(pos_list = str_split(str_replace_all(pos, "\\s+", ""), ",")) %>%
    unnest(pos_list) %>%
    mutate(
      Position_num = as.integer(pos_list),
      mut_type = type_label
    ) %>%
    filter(!is.na(Position_num)) %>%
    select(sum_HE, Position_num, mut_type)
}

############################ Read and prepare tables ###########################
# ---------------------------- Coverage ----------------------------------------
table_coverage_path <- file.path(path_cov,"01-Position_counts")
files_cov <- list.files(table_coverage_path, pattern = "^HE")

coverage_table <- data.frame()
for (file in files_cov) {
  name <- str_split(file, "_")[[1]][1]
  table <- read.table(paste0(table_coverage_path, "/", file), sep = "\t", header = TRUE)
  table$Sample <- name
  coverage_table <- rbind(coverage_table, table)
}
coverage_table_sum <- coverage_table %>%
  group_by(Position) %>%
  summarise(coverage = sum(coverage), .groups = "drop")

# ------------------------------- mm --------------------------------------
table_origin <- read.table(file.path(path_mm,"Unique_changes_longread.tsv"), sep = "\t", header = TRUE)
table_origin_rnase <- table_origin %>%
  select(-starts_with("LH")) %>%
  filter(rowSums(across(starts_with("HE")), na.rm = TRUE) != 0)
  
write.table(table_origin_rnase, file = file.path(path_mm, "Unique_changes_longread_rnase.tsv"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE)  

table_origin_filt <- table_origin_rnase %>% 
  mutate(sum_HE = rowSums(across(starts_with("HE")), na.rm = TRUE)) %>%
  select(sum_HE, mm, del, ins, mm_base_change)



# Long tables for ins/del
ins_long <- explode_pos(table_origin_filt, "ins", "ins")
ins_pos_counts <- ins_long %>%
  group_by(Position_num) %>%
  summarise(n_ins = sum(sum_HE), .groups = "drop") %>%
  left_join(coverage_table_sum %>% rename(Position_num = Position), by = "Position_num") %>%
  mutate(prop_ins = n_ins / coverage)

del_long <- explode_pos(table_origin_filt, "del", "del")
del_pos_counts <- del_long %>%
  group_by(Position_num) %>%
  summarise(n_del = sum(sum_HE), .groups = "drop") %>%
  left_join(coverage_table_sum %>% rename(Position_num = Position), by = "Position_num") %>%
  mutate(prop_del = n_del / coverage)

# Long tables for mm
table_mm_long <- table_origin_filt %>%
  mutate(seq_id = row_number()) %>%
  select(seq_id, sum_HE, mm, mm_base_change) %>%
  mutate(
    mm = str_trim(as.character(mm)),
    mm_base_change = str_trim(as.character(mm_base_change))
  ) %>%
  filter(
    !is.na(mm), mm != "",
    !is.na(mm_base_change), mm_base_change != ""
  ) %>%
  rowwise() %>%
  mutate(
    mm_list  = list(str_split(str_replace_all(mm, "\\s+", ""), ",")[[1]]),
    chg_list = list(str_split(mm_base_change, ",")[[1]] %>% str_trim())
  ) %>%
  mutate(
    n_mm = length(mm_list),
    chg_list = list({
      ch <- chg_list
      if (length(ch) < n_mm) ch <- c(ch, rep(NA_character_, n_mm - length(ch)))
      if (length(ch) > n_mm) ch <- ch[seq_len(n_mm)]
      ch
    })
  ) %>%
  ungroup() %>%
  mutate(i = map(mm_list, seq_along)) %>%
  unnest(c(i, mm_list, chg_list)) %>%
  transmute(
    seq_id,
    sum_HE,
    mm_position = as.integer(mm_list),
    mm_base_change = chg_list
  ) %>%
  filter(!is.na(mm_position), !is.na(mm_base_change), mm_base_change != "")

# Summarise mm per position and type of change
mm_pos_change_sum <- table_mm_long %>%
  group_by(mm_position, mm_base_change) %>%
  summarise(n_mm = sum(sum_HE), .groups = "drop") %>%
  left_join(coverage_table_sum %>% rename(mm_position = Position), by = "mm_position") %>%
  mutate(prop_mm = n_mm / coverage)

# Classification between Transition / Transversion
mm_pos_change_sum_class <- mm_pos_change_sum %>%
  mutate(
    mm_base_change = str_replace_all(mm_base_change, "\\s+", ""),
    mm_base_change = str_replace_all(mm_base_change, "T", "U"),
    ref = str_sub(mm_base_change, 1, 1),
    alt = str_sub(mm_base_change, -1, -1),
    mut_class = case_when(
      (ref == "A" & alt == "G") | (ref == "G" & alt == "A") |
        (ref == "C" & alt == "U") | (ref == "U" & alt == "C") ~ "Transition",
      (ref %in% c("A", "C", "G", "U") & alt %in% c("A", "C", "G", "U") & ref != alt) ~ "Transversion",
      TRUE ~ "Other"
    )
  ) %>%
  filter(mut_class != "Other")

# Assign color to change
trans_changes <- sort(unique(mm_pos_change_sum_class$mm_base_change[mm_pos_change_sum_class$mut_class == "Transition"]))
tv_changes <- sort(unique(mm_pos_change_sum_class$mm_base_change[mm_pos_change_sum_class$mut_class == "Transversion"]))

trans_cols <- setNames(viridis(length(trans_changes), option = "D"), trans_changes)
tv_cols <- setNames(viridis(length(tv_changes), option = "C"), tv_changes)

# Separate data per panel
mm_trans_df <- mm_pos_change_sum_class %>% filter(mut_class == "Transition")
mm_tv_df <- mm_pos_change_sum_class %>% filter(mut_class == "Transversion")

# ----------------------- Plots ------------------------------------------------
max_y <- max(
  mm_trans_df$prop_mm,
  mm_tv_df$prop_mm,
  ins_pos_counts$prop_ins,
  del_pos_counts$prop_del,
  na.rm = TRUE
)

pos_limits <- c(0, 298)
pos_breaks <- seq(1, 297, by = 5)

x_scale_common <- scale_x_continuous(
  limits = pos_limits,
  breaks = pos_breaks,
  expand = c(0, 0)
)

# Coverage
cov_plot <- ggplot(coverage_table_sum, aes(x = Position, y = coverage, group = 1)) +
  geom_area(fill = "grey60", alpha = 0.25, position = "identity") +
  geom_line(colour = "grey30", linewidth = 0.6) +
  theme_minimal() +
  labs(x = "Position", y = "Absolute counts", title = "Coverage") +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold"),
    legend.position = "none"
  )
write.table(coverage_table_sum,file.path(out_dir_table,"Cov_plot.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)

# Transition
mm_trans_plot <- ggplot(
  mm_trans_df,
  aes(x = mm_position, y = prop_mm, fill = mm_base_change)
) +
  geom_col(width = 0.9) +
  scale_y_continuous(limits = c(0, max_y)) +
  scale_fill_manual(values = trans_cols, drop = FALSE) +
  theme_minimal() +
  labs(x = NULL, y = "Proportion", fill = "Base change", title = "Transitions") +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.position = "right"
  )
write.table(mm_trans_df,file.path(out_dir_table,"trans_plot.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)

# Transversion
mm_tv_plot <- ggplot(
  mm_tv_df,
  aes(x = mm_position, y = prop_mm, fill = mm_base_change)
) +
  geom_col(width = 0.9) +
  scale_y_continuous(limits = c(0, max_y)) +
  scale_fill_manual(values = tv_cols, drop = FALSE) +
  theme_minimal() +
  labs(x = NULL, y = "Proportion", fill = "Base change", title = "Transversions") +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.position = "right"
  )
write.table(mm_tv_df,file.path(out_dir_table,"Tv_plot.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)

# Insertion
ins_plot <- ggplot(
  ins_pos_counts,
  aes(x = Position_num, y = prop_ins)
) +
  geom_col(width = 0.9) +
  scale_y_continuous(limits = c(0, max_y)) +
  theme_minimal() +
  labs(x = NULL, y = "Proportion", title = "Insertions") +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold"),
    legend.position = "none"
  )
write.table(ins_pos_counts,file.path(out_dir_table,"Ins_plot.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)

# Deletion
del_plot <- ggplot(
  del_pos_counts,
  aes(x = Position_num, y = prop_del)
) +
  geom_col(width = 0.9) +
  scale_y_continuous(limits = c(0, max_y)) +
  theme_minimal() +
  labs(x = NULL, y = "Proportion", title = "Deletions") +
  theme(
    axis.text.x = element_text(size = 12, angle = 90, hjust = 1),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 15, face = "bold"),
    legend.position = "none"
  )
write.table(del_pos_counts, file.path(out_dir_table,"Del_plot.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)

cov_plot <- cov_plot + x_scale_common
mm_trans_plot <- mm_trans_plot + x_scale_common
mm_tv_plot    <- mm_tv_plot + x_scale_common
ins_plot      <- ins_plot + x_scale_common
del_plot      <- del_plot + x_scale_common

# Combine
combined_plot_all <- (
  (cov_plot + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5))) /
    (mm_trans_plot + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5))) /
    (mm_tv_plot + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5))) /
    (ins_plot + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5))) /
    (del_plot + theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5)))
) +
  plot_layout(
    heights = c(0.5, 0.8, 0.8, 0.5, 0.5),
    guides = "collect"
  ) &
  theme(
    legend.position = "right"
  )

ggsave(
  paste0(out_dir_plot, "/FigureS4.svg"),
  combined_plot_all,
  width = 20, height = 15, dpi = 300, bg = "white"
)

################################################################################
############################### Boxplot 6 samples ############################
################################################################################
dupled <- read_xlsx("/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/HSVd_positions_huecos.xlsx")
dupled_list <- list(
  "5nt" = dupled[, c("pos5", "index")],
  "3nt" = dupled[, c("pos3", "index")]
)

expanded_table <- read.table(
  file.path(path_mm,"Expanded_mut_table_prop_rnase.tsv"),
  sep = "\t", header = TRUE
)

# Calcular proporción por muestra y posición, luego resumir con media y sd
rnase_sum <- expanded_table %>%
  group_by(Position,sample) %>%
  summarise(
    prop_obs = sum(prop_obs, na.rm = TRUE),
    .groups = "drop"
  ) 


for (frame in names(dupled_list)) {
  
  table <- na.omit(dupled_list[[frame]])
  
  colname_pos <- as.character(colnames(table[, 1]))
  
  plot_table <- right_join(rnase_sum, table, by = c("Position" = colname_pos))
  
    
  p <- ggplot(
    plot_table,
    aes(x = factor(Position), y = prop_obs)
  ) +
    geom_boxplot() +
    geom_jitter(
      aes(color = sample),
      width = 0.2,
      size = 2
    ) +
    scale_x_discrete(
      breaks = function(x) x[seq(1, length(x), by = 5)]
    ) +
    theme_minimal() +
    labs(
      x = "Position",
      y = "Mean observed mutation proportion",
      color = "Sample"
    )
  
  ggsave(
    paste0(out_dir_plot, "/FigureS3_boxplot_", frame, ".svg"),
    p,
    width = 30, height = 5, dpi = 300, bg = "white"
  )
}

################################################################################
############################### Region frequency distribution ##################
################################################################################
region_position <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/Region_position_viroid.tsv",sep = "\t", header = TRUE)

rnase_accumulative <- expanded_table %>%
  
  group_by(Position, sample) %>%
  
  summarise(
    mut_count = sum(mut_count, na.rm = TRUE),
    coverage = first(coverage),
    .groups = "drop"
  ) %>%
  
  group_by(Position) %>%
  
  summarise(
    mut_count = sum(mut_count, na.rm = TRUE),
    coverage = sum(coverage, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
  proportion = mut_count / coverage
)

rnase_accumulative_region <- merge(region_position, rnase_accumulative, by = "Position" )
rnase_accumulative_region <- rnase_accumulative_region %>%
  mutate(
    percentage = proportion * 100
  )

p_density <- ggplot(
  rnase_accumulative_region,
  aes(x = percentage)
) +
  
  geom_density(
    linewidth = 0.8,
    adjust = 0.05
  ) +
  
  facet_wrap(
    ~ Region_name
  ) +
  
  labs(
    x = "Mutational frequency (%)",
    y = "Density"
  ) +
  
  theme_bw() +
  
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )


region_summary <- rnase_accumulative_region %>%
  group_by(Region_name) %>%
  summarise(
    
    n_positions = n(),
    
    # Central tendency
    median = median(
      percentage,
      na.rm = TRUE
    ),
    
    mean = mean(
      percentage,
      na.rm = TRUE
    ),
    
    # Dispersion
    Q25 = quantile(
      percentage,
      0.25,
      na.rm = TRUE
    ),
    
    Q75 = quantile(
      percentage,
      0.75,
      na.rm = TRUE
    ),
    
    IQR = IQR(
      percentage,
      na.rm = TRUE
    ),
    
    MAD = mad(
      percentage,
      na.rm = TRUE
    ),
    
    # Upper tail
    P90 = quantile(
      percentage,
      0.90,
      na.rm = TRUE
    ),
    
    P95 = quantile(
      percentage,
      0.95,
      na.rm = TRUE
    ),
    
    P99 = quantile(
      percentage,
      0.99,
      na.rm = TRUE
    ),
    
    maximum = max(
      percentage,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

###############################################################################
# Save results
################################################################################

# Save density plot
ggsave(
  filename = file.path(
    out_dir_plot,
    "Region_mutational_frequency_density.svg"
  ),
  plot = p_density,
  width = 9,
  height = 7,
  dpi = 300
)


# Save summary statistics
write.table(
  region_summary,
  file = file.path(
    out_dir_table,
    "Region_mutational_frequency_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
