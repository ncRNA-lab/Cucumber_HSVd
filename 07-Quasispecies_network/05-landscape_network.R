# =========================================================
# 3D accumulation landscape of putative haplotypes
# =========================================================
# This script generates a three-dimensional landscape
# representation of the accumulation of each putative
# haplotype identified in the viroid quasispecies network.
#
# The input is an XGMML file exported from Cytoscape that
# contains the spatial coordinates of each node after
# network layout optimization. Each node corresponds to a
# unique putative haplotype sequence, and its associated
# "accumulation" attribute represents its abundance in the
# sequencing dataset.
#
# The workflow performs the following steps:
#   1. Reads the XGMML network file.
#   2. Extracts node coordinates (x, y) from the Cytoscape
#      layout and the accumulation value for each haplotype.
#   3. Uses frequency accumulation as the z-axis to reconstruct a
#      three-dimensional abundance landscape.
#   4. Builds a triangulated 3D mesh surface to visualize
#      the topological distribution of haplotype abundance
#      across sequence space.
#   5. Highlights the canonical sequence as a separate
#      reference point in the landscape.
#
# This visualization provides an intuitive representation
# of the mutational fitness landscape / abundance landscape
# of the viroid quasispecies population, where peaks
# correspond to highly accumulated haplotypes and valleys
# represent low-frequency variants.
# =========================================================

library(xml2)
library(plotly)
library(htmlwidgets)
library(dplyr)
library(readr)
# =========================
# 1. Read XGMML file
# =========================

# leer fichero
doc <- read_xml("/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/Quasispecies_network_coord.xgmml")
doc <- xml_ns_strip(doc)
g <- read_rds("/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/network_igraph.rds")
nodes <- xml_find_all(doc, ".//node")

# =========================
# 2. Extract node coordinates and accumulation
# =========================
get_node_data <- function(n) {
  g <- xml_find_first(n, "./graphics")
  atts <- xml_find_all(n, "./att")
  
  att_names  <- xml_attr(atts, "name")
  att_values <- xml_attr(atts, "value")
  
  accumulation <- att_values[match("abundance", att_names)]
  node <- att_values[match("name", att_names)]
  
  data.frame(
    x = as.numeric(xml_attr(g, "x")),
    y = as.numeric(xml_attr(g, "y")),
    accumulation = as.numeric(accumulation),
    id = as.character(node)
  )
}

coords <- do.call(rbind, lapply(nodes, get_node_data))

# =========================
# 3. Calculate accumulation frequency
# =========================

coords <- coords %>% mutate(accumulation_freq = accumulation / sum(accumulation))

# =========================
# 4. Identify the highest accumulated haplotype
#    and remove it from the landscape mesh
# =========================
special_point <- coords %>% filter(accumulation == max(accumulation))

# Set a small height for visualization of the reference point
special_point$accumulation_freq <- 0.001

coords_filt <- coords %>% filter(accumulation != max(accumulation))

# =========================
# Identify the highest connected nodes
# =========================
node_degree <- igraph::degree(g)

# Nodes exceeding the null-model threshold
null_summary <- read.csv("/home/marnuesa/Documentos/Cucumber_HSVd/Results/07-Network_analysis/01-Table/Null_model_degree_summary.csv")
degree_threshold <- max(null_summary$degree,na.rm = TRUE)

empirical_degrees <- igraph::degree(g)
high_degree_nodes <- names(empirical_degrees[empirical_degrees > degree_threshold])

high_degree <- coords_filt %>%filter(id %in% high_degree_nodes)

# =========================
# 5) Plot
# =========================
fig <- plot_ly() %>%
  
  # 3D triangulated accumulation landscape
  add_trace(
    type = "mesh3d",
    x = coords_filt$x,
    y = coords_filt$y,
    z = coords_filt$accumulation_freq,
    intensity = coords_filt$accumulation_freq,
    colorscale = list(
      c(0.00, "#ece6ff"),
      c(0.35, "#9d7dff"),
      c(0.65, "#5b3f99"),
      c(1.00, "#2b2b2b")
    ),
    delaunayaxis = "z",
    text = coords_filt$id,
    hovertemplate = paste(
      "ID: %{text}<br>",
      "Accumulation frequency: %{z}<br>",
      "x: %{x}<br>",
      "y: %{y}"
    ),
    showscale = TRUE,
    name = "Accumulation landscape"
  ) %>%
  
  # Canonical sequence
  add_trace(
    type = "scatter3d",
    mode = "markers+text",
    x = special_point$x,
    y = special_point$y,
    z = special_point$accumulation_freq,
    textposition = "top center",
    marker = list(
      symbol = "x",
      size = 5,
      color = "black"
    ),
    name = "Canonical sequence"
  ) %>%
  
  # Top 10 accumulation peaks
  add_trace(
    data = high_degree,
    type = "scatter3d",
    mode = "markers+text",
    
    x = ~x,
    y = ~y,
    z = ~accumulation_freq,
    
    marker = list(
      size = 6,
      color = "red"
    ),
    
    name = "High-degree haplotypes"
  ) %>%
  layout(
    title = "3D accumulation landscape of putative haplotypes",
    scene = list(xaxis = list(title = "X"),
                 yaxis = list(title = "Y"),
                 zaxis = list(title = "Relative frequency"),
      # Oblique camera view
      camera = list(eye = list(x = 4,y = 1.7,z = 3),
                    center = list(x = 0,y = 0,z = 0),
                    up = list(x = 0, y = 0,z = 1)),
      aspectmode = "manual",
      
      aspectratio = list(x = 1,y = 1,z =1)
    ),
    margin = list(l = 20,r = 20,b = 20,t = 60)
  )



fig

saveWidget(fig, "/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/densidad_3d_replica_lyout_wo_labels.html", selfcontained = TRUE)

