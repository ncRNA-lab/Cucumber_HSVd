###############################################################################
# NETWORK DEGREE DISTRIBUTION AND COMMUNITY ANALYSIS
#
# Analyses:
#
# 1. Build empirical igraph network
# 2. Erdős-Rényi G(n,m) null-model degree distribution
# 3. Leave-one-node-out jackknife of the degree distribution
# 4. Degree vs sequence accumulation correlation
# 5. Leiden community detection and stability
#
###############################################################################

library(igraph)
library(ggplot2)
library(pheatmap)
library(moments)
library(nortest)
library(ggplot2)
library(scales)
library(ggrepel)
library(dplyr)

################################## plot metrics ##############################
common_theme <- theme_bw(base_size = 18) +
  theme(
    panel.grid.major = element_line(
      colour = "grey75",
      linewidth = 0.3
    ),
    panel.grid.minor = element_line(
      colour = "grey85",
      linewidth = 0.2
    ),
    # Axis titles: "Degree (k)", "P(K >= k)"
    axis.title = element_text(size = 22),
    # Axis tick labels
    axis.text = element_text(size = 18),
    # Legend labels
    legend.text = element_text( size = 18),
    legend.position = "bottom",
    # Plot title
    plot.title = element_text(size = 22,hjust = 0.5),
    plot.margin = margin( t = 10,r = 10,b = 10,l = 10)
  )

###############################################################################
# 0. PATHS
###############################################################################

output <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/07-Network_analysis"
output_table <- file.path(output, "01-Table")
output_plots <- file.path(output, "02-Plots")

###############################################################################
# LOAD DATA AND BUILD EMPIRICAL NETWORK
###############################################################################

edges <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/edges.tsv",
  sep = "\t",
  header = TRUE
)

nodes <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/nodes.tsv",
  sep = "\t",
  header = TRUE
)

# Build empirical network
g <- graph_from_data_frame(edges,directed = FALSE)

# Number of nodes and edges obtained directly from the empirical network
n <- vcount(g)
m <- ecount(g)

# Empirical node degrees obtained directly from igraph
empirical_degrees <- igraph::degree(g)

###############################################################################
# CCDF FUNCTION
###############################################################################
ccdf <- function(x, k) {
  sapply(k,function(i) mean(x >= i))
}

###############################################################################
# EMPIRICAL DEGREE DISTRIBUTION
###############################################################################
empirical_k <- sort(unique(empirical_degrees))

empirical_k <- empirical_k[empirical_k > 0]

empirical_df <- data.frame(
  degree = empirical_k,
  ccdf = ccdf(empirical_degrees,empirical_k)
)

emp_components <- components(g)

empirical_metrics <- data.frame(
  metric = c("Number of components","Diameter","Largest component size","Largest component fraction"),
  empirical = c(
    emp_components$no,
    diameter(g, directed = FALSE, unconnected = TRUE),
    max(emp_components$csize),
    max(emp_components$csize) / vcount(g)
  )
)
###############################################################################
# MODULE: NULL MODEL DEGREE DISTRIBUTION
#
# The empirical network is compared with Erdős-Rényi G(n,m) networks
# containing exactly the same number of nodes and edges.
###############################################################################
###############################################################################
# GENERATE NULL NETWORKS
###############################################################################
nsim <- 100000

set.seed(123)

degree_distributions <- replicate(
  nsim,
  degree(sample_gnm(n = n,m = m,directed = FALSE)),
  simplify = FALSE
)

###############################################################################
# NULL-MODEL CCDFs
###############################################################################
null_k <- sort(unique(unlist(degree_distributions)))

null_k <- null_k[null_k > 0]

ccdf_null_matrix <- sapply(degree_distributions,
  function(x) {
    ccdf(x,null_k)
  }
)

###############################################################################
# NULL-MODEL SUMMARY
###############################################################################

q95_null <- t(apply( ccdf_null_matrix, 1, quantile, probs = c( 0.025, 0.975)))

max_null_degree <- sapply(degree_distributions, max)

null_summary <- data.frame(
  degree = null_k,
  median = apply(ccdf_null_matrix, 1, median),
  lower95 = q95_null[,1],
  upper95 = q95_null[,2],
  minimum = apply(ccdf_null_matrix,1,min),
  maximum = apply(ccdf_null_matrix,1,max),
  prob_reach_degree = sapply(null_k,function(k) {
    mean(max_null_degree >= k)
    }
  )
)

###############################################################################
# PREPARE NULL MODEL DATA FOR PLOTTING
###############################################################################
y_bottom <- min(
  c(empirical_df$ccdf[empirical_df$ccdf > 0],
    null_summary$median[null_summary$median > 0],
    null_summary$maximum[null_summary$maximum > 0])
)

band_df <- subset(null_summary,minimum > 0)

median_df <- subset(null_summary,median > 0)

rare_tail_df <- subset(null_summary,median == 0 & maximum > 0)

rare_tail_df$plot_y <- y_bottom

rare_tail_df$label <- paste0(round(100 * rare_tail_df$prob_reach_degree,2),"%")

###############################################################################
# PLOT EMPIRICAL VS NULL MODEL
###############################################################################

x_major <- c(1,2,5,10,20,50,100)
x_minor <- c(3,4,7,8,15,30,40,60,70,80,90)
y_major <- c(1,0.5,0.1,0.05,0.01,0.005,0.001,0.0005)
y_minor <- c(0.2,0.3,0.4,0.02,0.03,0.04,0.002,0.003,0.004)

p_null <- ggplot() +
  geom_ribbon(data = band_df,aes(x = degree, ymin = minimum, ymax = maximum),
    fill = "grey85",
    alpha = 0.55
  ) +
  geom_ribbon(data = band_df,aes(x = degree,ymin = lower95,ymax = upper95),
    fill = "grey55",
    alpha = 0.65
  ) +
  geom_point(data = median_df,aes(x = degree,y = median,shape = "Null median"),
    size = 3
  ) +
  geom_point(data = rare_tail_df,aes(x = degree,y = plot_y,shape = "Median = 0"),
    size = 3,
    fill = "black",
    colour = "black"
  ) +
  geom_text(data = rare_tail_df,aes(x = degree,y = plot_y * 1.25,label = label),
    angle = 45,
    size = 4
  ) +
  geom_line(data = empirical_df,aes(x = degree,y = ccdf,colour = "Empirical"),
    linewidth = 0.9
  ) +
  geom_point(data = empirical_df,aes(x = degree,y = ccdf,colour = "Empirical",shape = "Empirical"),
    size = 3
  ) +
  scale_x_log10(breaks = x_major,minor_breaks = x_minor) +
  scale_y_log10(breaks = y_major,minor_breaks = y_minor,limits = c(y_bottom,1)
  ) +
  scale_color_manual(values = c("Empirical" = "red")
  ) +
  scale_shape_manual(values = c(
      "Empirical" = 16,
      "Null median" = 16,
      "Median = 0" = 25)
  ) +
  labs(
    x = "Degree (k)",
    y = "P(K >= k)",
    title = NULL,
    colour = NULL,
    shape = NULL
  ) + common_theme

ggsave(filename = file.path(output_plots,"Empirical_null_degree_distribution.png"),
  plot = p_null,
  width = 12,
  height = 7,
  dpi = 300
)

ggsave(filename = file.path(output_plots,"Empirical_null_degree_distribution.svg"),
  plot = p_null,
  width = 15,
  height = 8
)

write.csv(null_summary,file.path(output_table,"Null_model_degree_summary.csv"),row.names = FALSE)

###############################################################################
# LEAVE-ONE-NODE-OUT JACKKNIFE: NETWORK ROBUSTNESS
###############################################################################

n_jackknife <- vcount(g)

jackknife_metrics <- vector("list",n_jackknife)

for (i in seq_len(n_jackknife)) {
  # Remove one node
  removed_node <- V(g)$name[i]
  
  g_jack <- delete_vertices(g,V(g)[i])
  
  # Components
  comp_jack <- components(g_jack)
  
  # Store network-level metrics
  jackknife_metrics[[i]] <- data.frame(
    removed_node = removed_node,
    n_components = comp_jack$no,
    diameter = diameter(g_jack, directed = FALSE,unconnected = TRUE),
    largest_component = max(comp_jack$csize),
    largest_component_fraction = max(comp_jack$csize) / vcount(g_jack)
  )
}

jackknife_metrics <- bind_rows(jackknife_metrics)

###############################################################################
# JACKKNIFE SUMMARY: NETWORK ROBUSTNESS
###############################################################################
degree_g <- degree(g)

central_node <- names(degree_g[which.max(degree_g)])

jackknife_metrics <- jackknife_metrics %>%
  mutate(
    node_type = if_else(
      removed_node == central_node,
      "Central node",
      "Other nodes"
    )
  )

p_jackknife_robustness <- ggplot(
  jackknife_metrics,
  aes(x = n_components, y = largest_component_fraction,shape = node_type)) +
  geom_point(size = 3,alpha = 0.8) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1)
  ) +
  scale_x_log10(
    labels = scales::label_number()
  ) +
  labs(
    x = "Number of components",
    y = "Largest connected component",
    color = "Removed node",
    shape = "Removed node"
  ) +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

ggsave(filename = file.path(output_plots,"Jackknife_components.svg"),
  plot = p_jackknife_robustness,
  width = 5,
  height = 3.5
)

write.csv(jackknife_metrics,file.path(output_table,"Jackknife_metrics.csv"),row.names = FALSE)

###############################################################################
# MODULE: DEGREE VS SEQUENCE ACCUMULATION
###############################################################################

nodes_cor <- nodes[nodes$abundance != max(nodes$abundance,na.rm = TRUE),]

cor_spearman <- cor.test(nodes_cor$degree,nodes_cor$abundance,
  method = "spearman",
  exact = FALSE)

rho <- unname(cor_spearman$estimate)

p_value <- cor_spearman$p.value

cor_label <- paste0("rs = ",round(rho,3),"\nP =", p_value)

p_cor <- ggplot(nodes_cor,aes(x = degree,y = abundance)) +
  geom_point(alpha = 0.6,size = 1.8) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = cor_label,
    hjust = 1.1,
    vjust = 1.3,
    size = 5
  ) +
  scale_x_log10(labels = scales::label_number()) +
  scale_y_log10(labels = scales::label_number()) +
  labs(
    x = "Node degree",
    y = "Sequence abundance",
    title = "Relationship between node degree and sequence abundance"
  ) +
  theme_classic(base_size = 14)

ggsave(file.path(output_plots, "/Degree_abundance_Spearman_correlation.png"),
  p_cor,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(file.path(output_plots,"/Degree_abundance_Spearman_correlation.svg"),
  p_cor,
  width = 8,
  height = 6
)

###############################################################################
# MODULE: LEIDEN COMMUNITY DETECTION AND STABILITY ANALYSIS
#
# The Leiden algorithm is run 100,000 times to evaluate the stability of
# community detection and modularity.
###############################################################################
n_runs <- 100000

set.seed(123)

n_communities <- numeric(n_runs)

modularity_values <- numeric(n_runs)

memberships <- matrix(
  NA_integer_,
  nrow = vcount(g),
  ncol = n_runs,
  dimnames = list(V(g)$name,paste0("run_", seq_len(n_runs)))
)

for (i in seq_len(n_runs)) {
  
  leiden_result <- cluster_leiden(g,objective_function = "modularity")
  
  mem <- membership(leiden_result)
  
  memberships[, i] <- mem
  
  n_communities[i] <- length(unique(mem))
  
  modularity_values[i] <- modularity(g,mem)
}

###############################################################################
# LEIDEN SUMMARY
###############################################################################

leiden_summary <- data.frame(
  run = seq_len(n_runs),
  n_communities = n_communities,
  modularity = modularity_values
)

communities_table <- table(n_communities)

summary_table <- data.frame(
  Measure = c("Number of communities","Modularity (Q)"),
  Mean = c(mean(n_communities),mean(modularity_values)),
  SD = c(sd(n_communities),sd(modularity_values)),
  Median = c(median(n_communities),median(modularity_values)),
  Q25 = c(
    unname(quantile(n_communities,0.25)),
    unname(quantile(modularity_values,0.25))
  ),
  Q75 = c(
    unname(quantile(n_communities,0.75)),
    unname(quantile(modularity_values,0.75))
  )
)

community_frequency <- data.frame(
  n_communities = as.numeric(names(communities_table)),
  frequency = as.numeric(communities_table),
  percentage = as.numeric(prop.table(communities_table) * 100)
)

write.csv(summary_table,file.path(output_table,"Leiden_summary_statistics.csv"),row.names = FALSE)
write.csv(community_frequency,file.path(output_table,"Leiden_number_of_communities_frequency.csv"),row.names = FALSE)

##############################################################################
# NUMBER OF COMMUNITIES DISTRIBUTION
###############################################################################
communities_plot <- ggplot(
  leiden_summary,aes(x = n_communities)) +
  geom_histogram(
    bins = length(unique(n_communities)),
    colour = "grey20",
    fill = "grey70"
  ) +
  scale_x_continuous(breaks = sort(unique(n_communities))) +
  labs(
    x = "Number of communities",
    y = "Frequency",
    title = "Number of communities across Leiden runs"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(output_plots,"Leiden_number_of_communities.svg"),
  communities_plot,
  width = 5,
  height = 3
)

###############################################################################
# MODULARITY DISTRIBUTION
###############################################################################

modularity_values <- leiden_summary$modularity

modularity_stats <- data.frame(
  n = length(modularity_values),
  mean = mean(modularity_values),
  median = median(modularity_values),
  sd = sd(modularity_values),
  variance = var(modularity_values),
  coefficient_variation = sd(modularity_values) /
    mean(modularity_values),
  minimum = min(modularity_values),
  maximum = max(modularity_values),
  range = diff(range(modularity_values)),
  Q1 = quantile(modularity_values,0.25),
  Q3 = quantile(modularity_values,0.75),
  IQR = IQR(modularity_values),
  skewness = skewness(modularity_values),
  kurtosis = kurtosis(modularity_values)
)

modularity_stats <- modularity_stats %>%
  mutate(
    
    # Convert Pearson kurtosis to excess kurtosis
    excess_kurtosis = kurtosis - 3,
    
    # Standard error of sample skewness
    skewness_SE = sqrt(
      (6 * (n - 2)) /
        ((n + 1) * (n + 3))
    ),
    
    # Standard error of sample excess kurtosis
    excess_kurtosis_SE = sqrt(
      (24 * n * (n - 2) * (n - 3)) /
        ((n + 1)^2 * (n + 3) * (n + 5))
    ),
    
    # Z-statistic for skewness
    skewness_Z = skewness / skewness_SE,
    
    # Z-statistic for excess kurtosis
    # Accounting for finite-sample bias under normality
    excess_kurtosis_Z = (
      excess_kurtosis + 6 / (n + 1)
    ) / excess_kurtosis_SE,
    
    # Two-sided p-values
    skewness_p_value = 2 * pnorm(-abs(skewness_Z)),
    excess_kurtosis_p_value = 2 * pnorm(-abs(excess_kurtosis_Z))
    
  ) %>%
  select(-kurtosis)

write.csv(
  modularity_stats,
  file.path(output_table, "Leiden_modularity_statistics_extended.csv"),
  row.names = FALSE
)
###############################################################################
# Plot
###############################################################################

modularity_plot <- ggplot(
  leiden_summary,aes(x = modularity)) +
  geom_histogram(aes(y = after_stat(density)),
    bins = 30,
    fill = "grey70",
    colour = "grey55",
    alpha = 0.18,
    linewidth = 0.3
  ) +
  geom_density(
    colour = "black",
    fill = "grey40",
    alpha = 0.20,
    linewidth = 1
  ) +
  labs(
    x = "Modularity (Q)",
    y = "Density",
    title = "Modularity across Leiden runs"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(output_plots,"Leiden_modularity_distribution.svg"),
  modularity_plot,
  width = 6,
  height = 4
)

###############################################################################
# NUMBER OF COMMUNITIES VS MODULARITY
###############################################################################
communities_modularity_plot <- ggplot(
  leiden_summary,aes(x = n_communities,y = modularity)) +
  geom_point(alpha = 0.6,size = 1.5) +
  labs(
    x = "Number of communities",
    y = "Modularity (Q)"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(output_plots,"Leiden_communities_vs_modularity.svg"),
  communities_modularity_plot,
  width = 8,
  height = 6
)

###############################################################################
# LEIDEN CO-ASSIGNMENT MATRIX
###############################################################################
n_nodes <- vcount(g)

coassignment <- matrix(
  0,
  nrow = n_nodes,
  ncol = n_nodes,
  dimnames = list(
    rownames(memberships),
    rownames(memberships)
  )
)

for (i in seq_len(n_runs)) {
  
  mem <- memberships[, i]
  
  coassignment <- coassignment +outer(mem,mem,FUN = "==")
}

coassignment <- coassignment / n_runs
###############################################################################
# IDENTIFY HIGH-DEGREE NODES
###############################################################################
degree_threshold <- max(null_summary$degree,na.rm = TRUE)

high_degree_nodes <- names(empirical_degrees[empirical_degrees > degree_threshold])

###############################################################################
# ORDER CO-ASSIGNMENT MATRIX
###############################################################################
coassignment_dist <- as.dist(1 - coassignment)

hc <- hclust(coassignment_dist,method = "average")

node_order <- hc$order

coassignment_ordered <- coassignment[node_order,node_order,drop = FALSE]

###############################################################################
# LABELS FOR HIGH-DEGREE NODES
###############################################################################
ordered_node_names <- rownames(coassignment_ordered)

axis_labels <- ifelse(
  ordered_node_names %in% high_degree_nodes,
  paste0(ordered_node_names," (k=",empirical_degrees[ordered_node_names],")"),""
  )

###############################################################################
# LEIDEN CO-ASSIGNMENT HEATMAP
###############################################################################
coassignment_colors <- colorRampPalette(
  c(
    "#FFFFFF",
    "#ece6ff",
    "#9d7dff",
    "#5b3f99",
    "#2d155f"
  )
)(100)

pheatmap::pheatmap(
  coassignment_ordered,
  
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  labels_row = axis_labels,
  labels_col = axis_labels,
  
  fontsize_row = 4,
  fontsize_col = 4,
  
  angle_col = "45",
  
  color = coassignment_colors,
  
  breaks = seq(0,1,length.out = 101),
  
  legend_breaks = c(0,0.25,0.5,0.75,1),
  
  legend_labels = c("0","0.25","0.50","0.75","1"),
  
  border_color = NA,
  
  main = "Leiden community co-assignment",
  
  filename = paste0(output_plots,"/Leiden_coassignment_heatmap.png"),
  width = 8,
  height = 7
)

###############################################################################
# MARK HIGH-DEGREE NODES ON THE DIAGONAL WITH A DIFFERENT COLOR
###############################################################################
# Positions of high-degree nodes in the ordered matrix
marked_idx <- which(rownames(coassignment_ordered) %in% high_degree_nodes)

# Copy matrix ONLY for plotting
coassignment_plot <- coassignment_ordered

# Assign a plotting-only value > 1 to selected diagonal cells
coassignment_plot[cbind(marked_idx,marked_idx)] <- 1.005

# Original co-assignment colors + special color for selected nodes
coassignment_colors_marked <- c(coassignment_colors,"#D73027")

# Normal scale from 0 to 1, plus an extra interval for marked cells
coassignment_breaks_marked <- c(seq(0,1,length.out = 101),1.01)

###############################################################################
# LABEL HIGH-DEGREE NODES ON THE DIAGONAL
###############################################################################
diagonal_labels <- matrix(
  "",
  nrow = nrow(coassignment_ordered),
  ncol = ncol(coassignment_ordered)
)

# Add node name only to selected diagonal cells
diagonal_labels[cbind(marked_idx,marked_idx)] <- rownames(coassignment_ordered)[marked_idx]

###############################################################################
# HEATMAP
###############################################################################
pheatmap::pheatmap(
  coassignment_plot,
  
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  show_rownames = FALSE,
  show_colnames = FALSE,
  
  color = coassignment_colors_marked,
  breaks = coassignment_breaks_marked,
  
  legend_breaks = c(0,0.25,0.5,0.75,1),
  
  legend_labels = c("0","0.25","0.50","0.75","1"),
  
  border_color = NA,
  
  main = "Leiden community co-assignment",
  
  filename = file.path(output_plots,"Leiden_coassignment_heatmap_wo_labels.png"),
  width = 10,
  height = 9
)

