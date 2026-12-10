# =========================================================
# Quasispecies network analysis of HSVd putative haplotypes
# =========================================================
#
# This script performs a set of exploratory and descriptive
# analyses on the quasispecies network generated from HSVd
# putative haplotypes.
#
# The analyses are based on node and edge tables and include:
#
#   1. Removal of the canonical/core sequence from node and
#      edge tables to focus the analyses on variant haplotypes.
#
#   2. Accumulation distribution analyses across mutational
#      groups, represented with horizontal boxplot:
#         - the full accumulation range
#
#   3. Waffle plots summarizing the relative contribution of
#      each mutational group according to:
#         - number of haplotypes
#         - total accumulation
#
#   4. Connectivity-based summaries of the network structure,
#      including:
#         - proportion of terminal haplotypes
#         - proportion of haplotypes connected only to the
#           canonical sequence
#
# Overall, this script provides a structural and abundance-
# based characterization of the viroid quasispecies network,
# allowing the comparison of haplotype classes according to
# mutational distance, accumulation, connectivity, and
# modular organization.
# =========================================================


# =========================================================
# Load required packages
# =========================================================
library(dplyr)
library(ggplot2)
library(tibble)
library(patchwork)
# =========================================================
# FUNCTIONS
# =========================================================
make_waffle_plot <- function(summary_df, colors, n_rows = 20, legend_title = "Group") {
  
  # Store real percentages for labels and rounded percentages for plotting
  summary_df <- summary_df %>%
    mutate(
      pct_label = round(prop * 100, 1),
      pct_plot = round(prop * 100)
    )
  
  # Force the waffle plot to contain exactly 100 squares
  diff <- 100 - sum(summary_df$pct_plot)
  if (diff != 0) {
    idx <- which.max(summary_df$prop)
    summary_df$pct_plot[idx] <- summary_df$pct_plot[idx] + diff
  }
  
  # Expand to one row per square
  waffle_df <- data.frame(
    mutation_group = rep(summary_df$mutation_group, summary_df$pct_plot)
  ) %>%
    mutate(
      id = row_number(),
      x = ((id - 1) %/% n_rows) + 1,
      y = n_rows - ((id - 1) %% n_rows)
    )
  
  # Create legend labels with decimal percentages
  labels_pct <- summary_df %>%
    mutate(label = paste0(mutation_group, " (", sprintf("%.1f", pct_label), "%)")) %>%
    select(mutation_group, label) %>%
    deframe()
  
  # Build waffle plot
  ggplot(waffle_df, aes(x = x, y = y, fill = mutation_group)) +
    geom_tile(color = "white", linewidth = 0.8) +
    scale_fill_manual(
      values = colors,
      labels = labels_pct,
      drop = FALSE
    ) +
    coord_equal() +
    theme_void() +
    labs(fill = legend_title)
}

# =========================================================
# Output paths
# =========================================================
output <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/07-Network_analysis"
output_table <- file.path(output, "01-Table")
output_plots <- file.path(output, "02-Plots")

dir.create(output_table,recursive = TRUE)
dir.create(output_plots,recursive = TRUE)

# =========================================================
# Input files
# =========================================================
edges_path <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/edges.tsv"
nodes_path <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/nodes.tsv"

nodes <- read.table(nodes_path, sep = "\t",header = TRUE)
nodes <- nodes %>%
  mutate(abundance_freq = abundance / sum(abundance))

edges <- read.table(edges_path, sep = "\t",header = TRUE)

core <- "||"

# =========================================================
# Remove core node from table
# =========================================================

nodes_filtered <- nodes[!(nodes$IDs == core), ]

# =========================================================
# Accumulation distribution across mutational groups
# =========================================================
nodes_filtered$mutation_group<- factor(
  nodes_filtered$mutation_group,
  levels = c("1", "2", "3", "4", "5", ">5")
)

colores_mut <- c(
  "1"  = "#440154",
  "2"  = "#365C8D",
  "3"  = "#1FA187",
  "4"  = "#4CC26C",
  "5"  = "#A0DA39",
  ">5" = "#FDE725"
)

p_full <- ggplot(
  nodes_filtered,
  aes(x = abundance_freq, y = mutation_group, fill = mutation_group)
) +
  geom_jitter(
    height = 0.1,
    size = 1,
    alpha = 0.5,
    shape = 21
  ) +
  geom_boxplot(
    width = 0.3,
    alpha = 0.7,
    outlier.shape = NA,
    orientation = "y",
    color = "black"
  ) +
  scale_fill_manual(values = colores_mut) +
  theme_bw() +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = NULL,
    x = "Frequency",
    y = NULL
  )

ggsave(
  filename = file.path(output_plots,"Distribution_abundace.svg"),
  plot = p_full,
  width = 3.3,
  height = 4,
  device = "svg"
)

# =========================================================
# Explored fraction of mm
# =========================================================
nodes_no_indels <- nodes_filtered %>%
  filter(
    grepl("\\|\\|$", IDs)
  )

genome_length <- 297

# Calculate observed and theoretical mutational space
explored_space <- nodes_no_indels %>%
  filter(mutation_group %in% as.character(1:5)) %>%
  mutate(
    mutations = as.numeric(mutation_group)) %>%
  count(
    mutations,
    name = "observed_haplotypes") %>%
  mutate(
    theoretical_haplotypes = choose(genome_length, mutations) * 3^mutations,
    fraction_explored = observed_haplotypes / theoretical_haplotypes)

p_explored <- ggplot(
  explored_space,
  aes(
    x = fraction_explored,
    y = mutations)) +
  
  geom_path(
    linewidth = 0.9) +
  
  geom_point(
    size = 3) +
  
  # Fractions will be extremely small
  scale_x_log10(
    labels = scales::label_scientific()) +
  
  # Mutation 1 at the top and mutation 5 at the bottom
  scale_y_reverse(
    breaks = 1:5) +
  
  labs(
    x = "Fraction of theoretical mutational space explored",
    y = "Number of mutations") +
  
  theme_bw() +
  
  theme(panel.grid.minor = element_blank())

ggsave(
  filename = file.path(output_plots,"Explored_mutational_space_substitutions.svg"),
  plot = p_explored,
  width = 3,
  height = 5,
  device = "svg"
)

# =========================================================
# Waffle plots by mutational group composition
# =========================================================
summary_count <- nodes_filtered %>%
  count(mutation_group) %>%
  mutate(prop = n / sum(n)) %>%
  select(mutation_group, prop)

p_count <- make_waffle_plot(
  summary_df = summary_count,
  colors = colores_mut,
  n_rows = 20,
  legend_title = "Group"
)

ggsave(
  file.path(output_plots,"waffle_by_row_count.svg"),
  plot = p_count,
  width = 5,
  height = 8,
  device = "svg"
)

# =========================================================
# Waffle plot based on total accumulation
# =========================================================
summary_acc <- nodes_filtered %>%
  group_by(mutation_group) %>%
  summarise(total_ab = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(prop = total_ab / sum(total_ab)) %>%
  select(mutation_group, prop)

p_acc <- make_waffle_plot(
  summary_df = summary_acc,
  colors = colores_mut,
  n_rows = 20,
  legend_title = "Group"
)

ggsave(
  file.path(output_plots,"waffle_by_accumulation.svg"),
  plot = p_acc,
  width = 5,
  height = 8,
  device = "svg"
)

# =========================================================
# Connectivity analyses
# =========================================================
terminal_nodes <- nodes_filtered %>%
  mutate(is_terminal = !(IDs %in% edges$from))

write.table(terminal_nodes,file.path(output_table,"Terminal_nodes.tsv"), sep = "\t", col.names = TRUE,row.names = FALSE)

terminal_summary <- terminal_nodes %>%
  group_by(mutation_group) %>%
  summarise(
    pct_terminal = mean(is_terminal) * 100,
    .groups = "drop"
  )

# ---------------------------------------------------------
# Nodes connected only to core node
# ---------------------------------------------------------
# Count all connections per node in original edge table
nodes_filtered <- nodes_filtered %>%
  mutate(
    only_core = !(IDs %in% edges$from) &
      sapply(IDs, function(id) {
        from_nodes <- edges$from[edges$to == id]
        length(from_nodes) > 0 &&
          all(from_nodes == core)
      })
  )

summary_only_core <- nodes_filtered %>%
  group_by(mutation_group) %>%
  summarise(
    n_total = n(),
    n_only_core = sum(only_core, na.rm = TRUE),
    percent_only_core = 100 * mean(only_core, na.rm = TRUE)
  ) %>%
  ungroup()

# ---------------------------------------------------------
# Connectivity barplots
# ---------------------------------------------------------
p_terminal <- ggplot(
  terminal_summary,
  aes(x = pct_terminal, y = mutation_group, fill = mutation_group)
) +
  geom_col(color = "grey10", linewidth = 0.2) +
  scale_fill_manual(values = colores_mut) +
  theme_bw() +
  labs(
    title = "Terminal sequences",
    x = "% of sequences",
    y = "Group"
  ) +
  theme(legend.position = "none")

p_canonical <- ggplot(
  summary_only_core,
  aes(x = percent_only_core, y = mutation_group, fill = mutation_group)
) +
  geom_col(color = "grey10", linewidth = 0.2) +
  scale_fill_manual(values = colores_mut) +
  theme_bw() +
  labs(
    title = "Connected only to canonical",
    x = "% of sequences",
    y = "Group"
  ) +
  theme(legend.position = "none")

# ---------------------------------------------------------
# Combine and save connectivity plots
# ---------------------------------------------------------
final_barplots <- p_terminal + p_canonical + plot_layout(ncol = 2)

ggsave(
  file.path(output_plots,"connectivity_barplots.svg"),
  final_barplots,
  width = 10,
  height = 3,
  device = "svg"
)

