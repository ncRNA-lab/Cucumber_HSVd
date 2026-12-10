library(ggplot2)
library(dplyr)
library(readr)
# ============================================================
# DEGREE DISTRIBUTION: EMPIRICAL AND FITTED CCDF
# Mannion and MacCarron (2023)
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# ============================================================
# 1. Load empirical degree distribution
# ============================================================

degrees <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph/Degrees.tsv",sep = "\t",header = FALSE)
input <- read.table("/home/marnuesa/Documentos/Cucumber_HSVd/Results/07-Network_analysis/01-Table/MLE_candidates.tsv",sep = "\t",header = TRUE)
output_table <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/07-Network_analysis/01-Table"
output_plot <-"/home/marnuesa/Documentos/Cucumber_HSVd/Results/07-Network_analysis/02-Plots"
  
colnames(degrees) <- "degree"
N <- nrow(degrees)
k_min <- 2
k_max <- max(degrees$degree)

delta <- mean(degrees$degree < k_min)
C <- 1 - delta

# ============================================================
# 2. Calculate empirical CCDF
# ============================================================

empirical <- degrees %>%
  count(degree, name = "frequency") %>%
  arrange(degree) %>%
  mutate(
    PMF = frequency / N,
    CCDF = rev(cumsum(rev(PMF)))
  )

# Save empirical distribution

write.table(
  empirical,
  paste0(output_table,"/empirical_distribution.tsv"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)

# ============================================================
# 3. Parameters estimated by MLE_functions.py
# ============================================================

# ============================================================
# 3. Extract parameters estimated by MLE_functions.py
# ============================================================
# Select fitted models for the specified k_min
models <- input[input$k_min == k_min, ]

# Function to extract model parameters
get_params <- function(model) {
  row <- models[models$distribution == model, ]
  return(c(row$parameter_1, row$parameter_2))
}

# Power law
alpha_pl <- get_params("Powerlaw")[1]

# Exponential
scale_exp <- get_params("Exponential")[1]

# Weibull
scale_wb <- get_params("Weibull")[1]
shape_wb <- get_params("Weibull")[2]

# Normal
mu_norm <- get_params("Normal")[1]
sigma_norm <- get_params("Normal")[2]

# Truncated power law
scale_tpl <- get_params("Trunc_PL")[1]
alpha_tpl <- get_params("Trunc_PL")[2]

# Lognormal
mu_ln <- get_params("Lognormal")[1]
sigma_ln <- get_params("Lognormal")[2]

# Poisson
lambda_pois <- get_params("Poisson")[1]
# ============================================================
# 4. Generate theoretical degree values
# ============================================================

# Extended support for approximating infinite sums

k_upper <- max(100000, k_max + 10000)

k <- seq(k_min, k_upper)

# ============================================================
# 5. Calculate theoretical probability mass functions
# ============================================================

# Power law

pl <- k^(-alpha_pl)

# Exponential

exp_dist <- exp(-k / scale_exp)

# Weibull

wb <- (k / scale_wb)^(shape_wb - 1) *
  exp(-(k / scale_wb)^shape_wb)

# Normal

norm_dist <- exp(
  -(k - mu_norm)^2 / (2 * sigma_norm^2)
)

# Truncated power law

tpl <- k^(-alpha_tpl) *
  exp(-k / scale_tpl)

# Lognormal

ln <- (1 / k) *
  exp(
    -(log(k) - mu_ln)^2 / (2 * sigma_ln^2)
  )

# Poisson

pois <- dpois(k, lambda = lambda_pois)

# ============================================================
# 6. Normalize probability mass functions
# ============================================================

pl <- pl / sum(pl)
exp_dist <- exp_dist / sum(exp_dist)
wb <- wb / sum(wb)
norm_dist <- norm_dist / sum(norm_dist)
tpl <- tpl / sum(tpl)
ln <- ln / sum(ln)
pois <- pois / sum(pois)

# ============================================================
# 7. Calculate theoretical CCDFs
# ============================================================

# Multiply by the empirical proportion of nodes with k >= k_min

fitted <- data.frame(
  degree = k,
  Powerlaw = C * rev(cumsum(rev(pl))),
  Exponential = C * rev(cumsum(rev(exp_dist))),
  Weibull = C * rev(cumsum(rev(wb))),
  Normal = C * rev(cumsum(rev(norm_dist))),
  Truncated_powerlaw = C * rev(cumsum(rev(tpl))),
  Lognormal = C * rev(cumsum(rev(ln))),
  Poisson = C * rev(cumsum(rev(pois)))
)

# Restrict plotted curves to the observed degree range

fitted <- fitted %>%
  filter(degree <= k_max)

# Convert to long format for ggplot2

fitted_long <- fitted %>%
  pivot_longer(
    cols = -degree,
    names_to = "Distribution",
    values_to = "CCDF"
  )

# Remove zero probabilities before log transformation

fitted_long <- fitted_long %>%
  filter(CCDF > 0)

# Save theoretical CCDF values
write.table(
  fitted_long,
  paste0(output_table,"/fitted_CCDF.tsv"),
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)
# ============================================================
# 8. Distribution labels and colors
# ============================================================

distribution_colors <- c(
  "Powerlaw"           = "black",
  "Weibull"            = "black",
  "Lognormal"          = "black",
  "Exponential"        = "grey60",
  "Normal"             = "grey60",
  "Truncated_powerlaw" = "grey60",
  "Poisson"            = "grey60"
)

distribution_linetypes <- c(
  "Powerlaw"           = "solid",
  "Weibull"            = "dashed",
  "Lognormal"          = "dotted",
  "Exponential"        = "longdash",
  "Normal"             = "dotdash",
  "Truncated_powerlaw" = "twodash",
  "Poisson"            = "22"
)

distribution_labels <- c(
  "Powerlaw"           = "Power law",
  "Weibull"            = "Weibull",
  "Lognormal"          = "Lognormal",
  "Exponential"        = "Exponential",
  "Normal"             = "Normal",
  "Truncated_powerlaw" = "Truncated power law",
  "Poisson"            = "Poisson"
)

# Define legend order

distribution_order <- c(
  "Powerlaw",
  "Weibull",
  "Lognormal",
  "Exponential",
  "Normal",
  "Truncated_powerlaw",
  "Poisson"
)

fitted_long$Distribution <- factor(
  fitted_long$Distribution,
  levels = distribution_order
)


# ============================================================
# 9. Plot empirical and fitted CCDFs
# ============================================================
p <- ggplot() +
  
  # Secondary distributions
  
  geom_line(
    data = fitted_long %>%
      filter(!Distribution %in%
               c("Powerlaw", "Weibull", "Lognormal")),
    aes(
      x = degree,
      y = CCDF,
      color = Distribution,
      linetype = Distribution
    ),
    linewidth = 0.8
  ) +
  
  # Main distributions
  
  geom_line(
    data = fitted_long %>%
      filter(Distribution %in%
               c("Powerlaw", "Weibull", "Lognormal")),
    aes(
      x = degree,
      y = CCDF,
      color = Distribution,
      linetype = Distribution
    ),
    linewidth = 1
  ) +
  
  # Empirical degree distribution
  
  geom_point(
    data = empirical %>% filter(degree > 0),
    aes(x = degree, y = CCDF),
    color = "red",
    shape = 16,
    size = 2,
    alpha = 1
  ) +
  
  # Minimum fitting degree
  
  geom_vline(
    xintercept = k_min,
    linetype = "dashed",
    color = "grey80",
    linewidth = 0.5
  ) +
  
  # Logarithmic axes
  
  scale_x_log10() +
  scale_y_log10() +
  
  # Distribution colors
  
  scale_color_manual(
    values = distribution_colors,
    breaks = distribution_order,
    labels = distribution_labels,
    name = "Distribution"
  ) +
  
  # Distribution line types
  
  scale_linetype_manual(
    values = distribution_linetypes,
    breaks = distribution_order,
    labels = distribution_labels,
    name = "Distribution"
  ) +
  
  coord_cartesian(
    ylim = c(0.5 / N, 1)
  ) +
  
  labs(
    x = "Degree (k)",
    y = expression(P(K >= k))
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    legend.key.width = grid::unit(1.5, "cm"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(color = "black"),
    panel.background = element_blank()
  )

print(p)

# ============================================================
# 10. Save figures
# ============================================================

ggsave(
  paste0(output_plot,"/CCDF_all_distributions.png"),
  plot = p,
  width = 14,
  height = 6,
  dpi = 600
)

ggsave(
  paste0(output_plot,"/CCDF_all_distributions.svg"),
  plot = p,
  width = 14,
  height = 6
)
