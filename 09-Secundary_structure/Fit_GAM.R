###############################################################################
# Gaussian location-scale GAM
#
# Objective:
# Assess the effect of mutation position on the mean and variability
# of ensemble diversity changes, accounting for nucleotide substitution type.
###############################################################################

library(mgcv)
library(dplyr)

# =========================
# Input arguments
# =========================

cat("[1/4] Reading input arguments\n")

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 5)

input_table <- args[1]
out_dir     <- args[2]
response    <- args[3]
k_mean      <- as.numeric(args[4])
k_scale     <- as.numeric(args[5])

out_dir <- file.path(out_dir, "02-Position")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# =========================
# Read and prepare data
# =========================

cat("[2/4] Preparing data\n")

data <- read.delim(input_table) %>%
  transmute(
    position = as.numeric(mm),
    mutation_type = as.factor(base_change),
    value = as.numeric(.data[[response]])
  ) %>%
  filter(
    is.finite(position),
    is.finite(value),
    !is.na(mutation_type)
  ) %>%
  mutate(
    mutation_type = droplevels(mutation_type)
  )

cat("Number of observations:", nrow(data), "\n")
cat("Number of positions:", n_distinct(data$position), "\n")

# =========================
# Fit GAM
# =========================

cat("[3/4] Fitting GAM\n")

model <- gam(
  list(
    value ~ s(position, k = k_mean) + mutation_type,
    ~ s(position, k = k_scale) + mutation_type
  ),
  family = gaulss(),
  data = data,
  method = "REML"
)

model_summary <- summary(model)

print(model_summary)

# Save complete model summary
capture.output(
  print(model_summary),
  file = file.path(out_dir, "GAM_summary.txt")
)

# Save positional effects on mean and variability
position_effects <- data.frame(
  component = c("Mean", "Standard deviation"),
  model_summary$s.table,
  row.names = NULL
)

write.table(
  position_effects,
  file = file.path(out_dir, "GAM_position_effects.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Save mutation type effects
mutation_effects <- data.frame(
  term = rownames(model_summary$p.table),
  model_summary$p.table,
  row.names = NULL
)

write.table(
  mutation_effects,
  file = file.path(out_dir, "GAM_mutation_effects.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Save model performance metrics
model_metrics <- data.frame(
  n_observations = nobs(model),
  deviance_explained = model_summary$dev.expl,
  AIC = AIC(model),
  BIC = BIC(model)
)

write.table(
  model_metrics,
  file = file.path(out_dir, "GAM_model_metrics.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Check and save basis dimension diagnostics
set.seed(123)

k_results <- k.check(model)

print(k_results)

k_results <- data.frame(
  term = rownames(k_results),
  k_results,
  row.names = NULL
)

write.table(
  k_results,
  file = file.path(out_dir, "GAM_k_check.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# =========================
# Plot positional effects
# =========================

cat("[4/4] Saving positional effect plots\n")

# Positional effect on mean ED change
svg(
  file.path(out_dir, "GAM_position_effect_mean.svg"),
  width = 8,
  height = 4
)

plot(
  model,
  select = 1,
  scale = 0,
  shade.col = "grey85",
  rug = TRUE,
  xlab = "Nucleotide position",
  ylab = "Partial effect on mean",
  main = "Positional effect on mean ED change"
)

abline(h = 0, lty = 2, col = "red")
abline(v = 151, lty = 3, col = "black", lwd = 1.5)


dev.off()

# Positional effect on ED variability
svg(
  file.path(out_dir, "GAM_position_effect_variability.svg"),
  width = 8,
  height = 4
)

plot(
  model,
  select = 2,
  scale = 0,
  shade.col = "grey85",
  rug = TRUE,
  xlab = "Nucleotide position",
  ylab = "Partial effect on log(SD - b)",
  main = "Positional effect on ED variability"
)

abline(h = 0, lty = 2, col = "red")
abline(v = 151, lty = 3, col = "black", lwd = 1.5)

dev.off()

cat("[OK] GAM analysis completed successfully\n")
sessionInfo()