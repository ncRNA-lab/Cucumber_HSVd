################################################################################
# AMOVA pipeline (poppr / adegenet) – Missing data dataset (locus-by-locus)
# Author: Marta Nuñez Salvador
# Date: 2026-03-25
#
# Description:
#   This script performs an Analysis of Molecular Variance (AMOVA) using sequence
#   data where each nucleotide position is treated as an independent haploid locus.
#
#   Workflow:
#     1) Reads FASTA files from each sample folder.
#     2) Builds a genotype matrix:
#          - rows = individual sequences (reads / haplotypes)
#          - columns = nucleotide positions (each position = one locus)
#     3) Converts ambiguous nucleotides ("N" / "n") to missing data (NA).
#     4) Constructs a genclone object assuming haploid SNP-like loci.
#     5) Runs hierarchical AMOVA with the structure:
#            Time / Population
#     6) Performs permutation tests (randtest) to assess significance.
#     7) Exports AMOVA tables and permutation summaries to a single Excel file.
#
# Notes:
#   - Missing data are handled in poppr.amova() using:
#         missing = "ignore"
#         cutoff  = 1
#     (i.e. loci are not removed based on missing data proportion).
#
################################################################################

suppressPackageStartupMessages({
  library(Biostrings)
  library(dplyr)
  library(adegenet)
  library(poppr)
  library(ade4)
  library(openxlsx)
})

################################################################################
# USER SETTINGS
################################################################################
# Dataset 2 (missing/non_canonical)
INPUT_MISSING <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/03-AMOVA/01-Reframe_w_Ns/02-Wo-indels"

# Output folder + Excel filename
OUTPUT_DIR <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/03-AMOVA/02-AMOVA_EXPORT"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUT_XLSX <- file.path(OUTPUT_DIR, "AMOVA_all_results.xlsx")

# FASTA filename expected inside each sample folder
FASTA_NAME <- "Reframed_sequences_reverse.fasta"

# How to handle missing data inside poppr.amova:
#   missing = "ignore" / "mean" / "zero" / "loci" / "genotype" (see ?poppr.amova)
#   cutoff  = threshold (e.g., 0.05 default; 1 means do not remove loci by cutoff)
AMOVA_MISSING_METHOD <- "ignore"
AMOVA_CUTOFF <- 1

# Permutations for randtest
N_PERM <- 999

################################################################################
# HELPERS
################################################################################

# Build Time from Pop name (customize if needed)
get_time_from_pop <- function(pop_name) {
  ifelse(grepl("^HED", pop_name), "T1",
         ifelse(grepl("^HEE", pop_name), "T2", "T3"))
}

# Read all sample folders and create a data.frame:
#   Pop + one column per position (characters A/C/G/U/N or NA)
build_final_matrix_from_folders <- function(input_path, fasta_name = FASTA_NAME,
                                            exclude_pattern = "^L") {
  folders <- list.files(input_path)
  final_matrix <- data.frame()
  
  for (folder in folders) {
    # Skip folders starting with L (as in your code)
    if (grepl(exclude_pattern, folder)) next
    
    fasta_path <- file.path(input_path, folder, fasta_name)
    if (!file.exists(fasta_path)) {
      message("Skipping (FASTA not found): ", fasta_path)
      next
    }
    
    rna <- readRNAStringSet(fasta_path)
    seqs <- as.character(rna)
    
    # Split sequences into columns (positions)
    dat <- do.call(rbind, strsplit(seqs, split = ""))
    
    # Add Pop metadata (folder name)
    geno_sample <- data.frame(Pop = factor(folder), dat, check.names = FALSE)
    
    # Stack rows
    final_matrix <- rbind(geno_sample, final_matrix)
  }
  
  final_matrix
}

# Replace "N"/"n" with NA in all columns except Pop
replace_N_with_NA <- function(final_matrix) {
  if (ncol(final_matrix) < 2) return(final_matrix)
  final_matrix[, -1] <- lapply(final_matrix[, -1, drop = FALSE], function(x) {
    x <- as.character(x)
    x[x %in% c("N", "n")] <- NA
    x
  })
  final_matrix
}

# Build genclone for loci AMOVA
build_genclone_loci <- function(final_matrix) {
  meta <- final_matrix[, 1, drop = FALSE]
  loci <- final_matrix[, -1, drop = FALSE]
  
  # name loci as pos1..posN
  colnames(loci) <- paste0("pos", seq_len(ncol(loci)))
  
  # Convert to genind (haploid, 1 char per locus)
  gi <- df2genind(
    loci,
    ploidy  = 1,
    ncode   = 1,
    type    = "codom",
    NA.char = NA
  )
  
  pop(gi) <- as.factor(meta$Pop)
  
  gc <- as.genclone(gi)
  
  # strata: Time + Pop
  strata(gc) <- data.frame(
    Time = factor(get_time_from_pop(as.character(meta$Pop))),
    Pop  = factor(as.character(meta$Pop))
  )
  
  setPop(gc) <- ~Pop
  gc
}

# Build genclone for haplotype AMOVA (collapse loci into a single string)
# IMPORTANT: df2genind cannot represent NA within a single haplotype cleanly.
# We will create haplotypes as strings; any NA in loci becomes "N" so it stays a character.
build_genclone_hap <- function(final_matrix) {
  meta <- final_matrix[, 1, drop = FALSE]
  loci <- final_matrix[, -1, drop = FALSE]
  
  loci_chr <- as.data.frame(lapply(loci, as.character), check.names = FALSE)
  
  # If there are NA, convert them to "N" inside haplotype so we can build a string
  loci_chr[is.na(loci_chr)] <- "N"
  
  hap <- apply(loci_chr, 1, paste0, collapse = "")
  hap_df <- data.frame(HAP = hap, stringsAsFactors = FALSE)
  
  gi_hap <- df2genind(hap_df, ploidy = 1, ncode = 1, type = "codom")
  pop(gi_hap) <- as.factor(meta$Pop)
  
  gc_hap <- as.genclone(gi_hap)
  
  strata(gc_hap) <- data.frame(
    Time = factor(get_time_from_pop(as.character(meta$Pop))),
    Pop  = factor(as.character(meta$Pop))
  )
  
  setPop(gc_hap) <- ~Pop
  gc_hap
}

# Convert randtest/krandtest object into (summary table + permutation values)
randtest_to_tables <- function(rt) {
  sim <- rt$sim
  obs <- rt$obs
  alter <- rt$alter
  pval <- rt$pvalue
  
  # Normalize sim into a matrix (nperm x ktests)
  if (is.null(dim(sim))) sim <- matrix(sim, ncol = 1)
  k <- ncol(sim)
  
  test_names <- colnames(sim)
  if (is.null(test_names)) test_names <- names(obs)
  if (is.null(test_names)) test_names <- paste0("Test_", seq_len(k))
  colnames(sim) <- test_names
  
  # obs vector
  if (length(obs) == 1 && k > 1) obs <- rep(obs, k)
  obs <- as.numeric(obs)[seq_len(k)]
  names(obs) <- test_names
  
  # Expected and SD from permutations
  expct <- colMeans(sim, na.rm = TRUE)
  sdev  <- apply(sim, 2, sd, na.rm = TRUE)
  std_obs <- (obs - expct) / sdev
  
  if (length(alter) == 1 && k > 1) alter <- rep(alter, k)
  if (length(pval)  == 1 && k > 1) pval  <- rep(pval,  k)
  
  summary <- data.frame(
    Test = test_names,
    Obs = obs,
    Expectation = expct,
    SD = sdev,
    Std.Obs = std_obs,
    Alter = alter[seq_len(k)],
    Pvalue = pval[seq_len(k)],
    stringsAsFactors = FALSE
  )
  
  sims <- data.frame(perm_id = seq_len(nrow(sim)), sim, check.names = FALSE)
  
  list(summary = summary, sims = sims)
}

# Write AMOVA object (ade4::amova output) + randtest results to workbook
add_amova_to_wb <- function(wb, amv, rt, base_name) {
  
  # ---------------- AMOVA sheet ----------------
  shA <- paste0(base_name, "_AMOVA")
  addWorksheet(wb, shA)
  
  r <- 1
  writeData(wb, shA, paste0("AMOVA: ", base_name), startRow = r, startCol = 1)
  r <- r + 2
  
  writeData(wb, shA, "results", startRow = r, startCol = 1); r <- r + 1
  writeData(wb, shA, amv$results, startRow = r, startCol = 1, rowNames = TRUE)
  r <- r + nrow(amv$results) + 3
  
  writeData(wb, shA, "componentsofcovariance", startRow = r, startCol = 1); r <- r + 1
  writeData(wb, shA, amv$componentsofcovariance, startRow = r, startCol = 1, rowNames = TRUE)
  r <- r + nrow(amv$componentsofcovariance) + 3
  
  writeData(wb, shA, "statphi", startRow = r, startCol = 1); r <- r + 1
  writeData(wb, shA, amv$statphi, startRow = r, startCol = 1, rowNames = TRUE)
  
  
  # ---------------- RANDTEST sheet (table only) ----------------
  shR <- paste0(base_name, "_RANDTEST")
  addWorksheet(wb, shR)
  
  obs <- rt$obs
  std <- rt$expvar$Std.Obs
  alt <- rt$alter
  pv  <- rt$pvalue
  
  k <- length(obs)
  
  # Robust test names (because names(rt$obs) can be NULL)
  test_names <- rt$names
  if (is.null(test_names) || length(test_names) == 0) test_names <- names(std)
  if (is.null(test_names) || length(test_names) == 0) test_names <- names(pv)
  if (is.null(test_names) || length(test_names) == 0) test_names <- paste0("Test_", seq_len(k))
  
  # Recycle alter/pvalue if they are scalars
  if (length(alt) == 1 && k > 1) alt <- rep(alt, k)
  if (length(pv)  == 1 && k > 1) pv  <- rep(pv,  k)
  
  rt_table <- data.frame(
    Test    = test_names,
    Obs     = as.numeric(obs),
    Std.Obs = as.numeric(std),
    Alter   = as.character(alt),
    Pvalue  = as.numeric(pv),
    check.names = FALSE
  )
  
  writeData(wb, shR, paste0("Randtest summary: ", base_name), startRow = 1, startCol = 1)
  repn <- if (!is.null(rt$rep)) rt$rep else NA
  writeData(wb, shR, paste0("Permutation number: ", repn), startRow = 2, startCol = 1)
  writeData(wb, shR, rt_table, startRow = 4, startCol = 1)
}
################################################################################
# MAIN: RUN BOTH DATASETS (refseq and missing)
################################################################################

run_dataset <- function(input_path, convert_N_to_NA = FALSE) {
  
  # ============================================================
  # 1. BUILD FINAL MATRIX
  # ============================================================
  
  fm <- build_final_matrix_from_folders(input_path)
  
  # Convert N to missing data BEFORE building genclone
  if (convert_N_to_NA) {
    fm <- replace_N_with_NA(fm)
  }
  
  
  # ============================================================
  # 2. MISSING DATA SUMMARY
  # ============================================================
  
  cat("\n=== Missing data per sequence ===\n")
  
  na_per_seq <- rowSums(is.na(fm[, -1]))
  print(summary(na_per_seq))
  
  cat("\nSequences completely NA:\n")
  print(sum(na_per_seq == ncol(fm) - 1))
  
  cat("\nMaximum NAs in one sequence:\n")
  print(max(na_per_seq))
  
  
  cat("\n=== Missing data per position ===\n")
  
  na_per_pos <- colSums(is.na(fm[, -1]))
  print(summary(na_per_pos))
  
  cat("\nPositions completely NA:\n")
  print(sum(na_per_pos == nrow(fm)))
  
  
  # ============================================================
  # 3. SHARED POSITIONS BETWEEN SEQUENCES
  # ============================================================
  
  x <- !is.na(fm[, -1])
  
  shared <- x %*% t(x)
  diag(shared) <- NA
  
  min_shared_before <- min(shared, na.rm = TRUE)
  zero_pairs_before <- sum(shared == 0, na.rm = TRUE) / 2
  
  cat("\nMinimum shared positions between sequences:\n")
  print(min_shared_before)
  
  cat("\nPairs with 0 shared positions:\n")
  print(zero_pairs_before)
  
  
  # ============================================================
  # 4. ZERO-OVERLAP PAIRS
  # ============================================================
  
  zero_pairs <- which(shared == 0, arr.ind = TRUE)
  
  # Keep each pair only once
  zero_pairs <- zero_pairs[
    zero_pairs[, 1] < zero_pairs[, 2],
    ,
    drop = FALSE
  ]
  
  pop <- as.character(fm$Pop)
  
  zero_df <- data.frame(
    seq1 = zero_pairs[, 1],
    seq2 = zero_pairs[, 2],
    pop1 = pop[zero_pairs[, 1]],
    pop2 = pop[zero_pairs[, 2]],
    stringsAsFactors = FALSE
  )
  
  zero_df$same_population <- zero_df$pop1 == zero_df$pop2
  
  
  cat("\nZero-overlap pairs within/between populations:\n")
  print(table(zero_df$same_population))
  
  cat("\nZero-overlap pairs by population:\n")
  print(table(zero_df$pop1, zero_df$pop2))
  
  
  # ============================================================
  # 5. SHARED-POSITION DISTRIBUTION BEFORE FILTERING
  # ============================================================
  
  shared_values <- shared[upper.tri(shared)]
  
  shared_quantiles_before <- quantile(
    shared_values,
    probs = c(
      0,
      0.001,
      0.01,
      0.05,
      0.25,
      0.50,
      0.75,
      0.95,
      1
    ),
    na.rm = TRUE
  )
  
  cat("\nShared-position quantiles before filtering:\n")
  print(shared_quantiles_before)
  
  
  # ============================================================
  # 6. ZERO-OVERLAP COMPARISONS PER SEQUENCE
  # ============================================================
  
  zero_per_seq <- rowSums(shared == 0, na.rm = TRUE)
  
  cat("\nZero-overlap comparisons per sequence:\n")
  print(summary(zero_per_seq))
  
  print(
    quantile(
      zero_per_seq,
      probs = c(
        0,
        0.50,
        0.75,
        0.90,
        0.95,
        0.99,
        1
      )
    )
  )
  
  
  # ============================================================
  # 7. GREEDY FILTERING OF ZERO-OVERLAP SEQUENCES
  # ============================================================
  
  shared_filtered <- shared
  
  # Original row indices represented in shared_filtered
  remaining_indices <- seq_len(nrow(fm))
  
  # Information about removed sequences
  removed_info <- data.frame(
    Original_index = integer(0),
    Population = character(0),
    Zero_overlap_pairs_at_removal = integer(0),
    stringsAsFactors = FALSE
  )
  
  
  while (any(shared_filtered == 0, na.rm = TRUE)) {
    
    # Number of zero-overlap comparisons for every remaining sequence
    zero_counts <- rowSums(
      shared_filtered == 0,
      na.rm = TRUE
    )
    
    # Sequence involved in the largest number of problematic pairs
    worst <- which.max(zero_counts)
    
    # Original index in fm
    original_index <- remaining_indices[worst]
    
    # Store information about this sequence
    removed_info <- rbind(
      removed_info,
      data.frame(
        Original_index = original_index,
        Population = as.character(fm$Pop[original_index]),
        Zero_overlap_pairs_at_removal = zero_counts[worst],
        stringsAsFactors = FALSE
      )
    )
    
    # Remove sequence from shared matrix
    shared_filtered <- shared_filtered[
      -worst,
      -worst,
      drop = FALSE
    ]
    
    # Remove corresponding original index
    remaining_indices <- remaining_indices[-worst]
  }
  
  
  removed <- removed_info$Original_index
  
  
  # ============================================================
  # 8. CREATE FILTERED DATASET
  # ============================================================
  
  fm_filtered <- fm[
    remaining_indices,
    ,
    drop = FALSE
  ]
  
  
  n_original <- nrow(fm)
  n_removed <- length(removed)
  n_retained <- nrow(fm_filtered)
  
  percentage_removed <- 100 * n_removed / n_original
  percentage_retained <- 100 * n_retained / n_original
  
  
  cat("\n=== FILTERING SUMMARY ===\n")
  
  cat("Sequences original:", n_original, "\n")
  cat("Sequences removed:", n_removed, "\n")
  cat("Sequences retained:", n_retained, "\n")
  
  cat(
    "Percentage removed:",
    percentage_removed,
    "%\n"
  )
  
  cat(
    "Percentage retained:",
    percentage_retained,
    "%\n"
  )
  
  
  # ============================================================
  # 9. SUMMARY BY POPULATION
  # ============================================================
  
  original_pop <- table(fm$Pop)
  
  removed_pop <- table(
    factor(
      removed_info$Population,
      levels = names(original_pop)
    )
  )
  
  retained_pop <- table(
    factor(
      fm_filtered$Pop,
      levels = names(original_pop)
    )
  )
  
  
  population_summary <- data.frame(
    Population = names(original_pop),
    Original_sequences = as.numeric(original_pop),
    Removed_sequences = as.numeric(removed_pop),
    Retained_sequences = as.numeric(retained_pop),
    stringsAsFactors = FALSE
  )
  
  
  population_summary$Percent_removed <-
    100 *
    population_summary$Removed_sequences /
    population_summary$Original_sequences
  
  
  population_summary$Percent_retained <-
    100 *
    population_summary$Retained_sequences /
    population_summary$Original_sequences
  
  
  cat("\n=== FILTERING BY POPULATION ===\n")
  print(population_summary)
  
  
  # ============================================================
  # 10. VERIFY SHARED POSITIONS AFTER FILTERING
  # ============================================================
  
  observed_filtered <- !is.na(
    fm_filtered[, -1]
  )
  
  shared_filtered_check <-
    observed_filtered %*%
    t(observed_filtered)
  
  diag(shared_filtered_check) <- NA
  
  
  zero_pairs_after <-
    sum(
      shared_filtered_check == 0,
      na.rm = TRUE
    ) / 2
  
  
  min_shared_after <-
    min(
      shared_filtered_check,
      na.rm = TRUE
    )
  
  
  cat("\n=== AFTER FILTERING ===\n")
  
  cat(
    "Pairs with zero shared positions:",
    zero_pairs_after,
    "\n"
  )
  
  cat(
    "Minimum shared positions:",
    min_shared_after,
    "\n"
  )
  
  
  # ============================================================
  # 11. SHARED-POSITION DISTRIBUTION AFTER FILTERING
  # ============================================================
  
  shared_values_after <-
    shared_filtered_check[
      upper.tri(shared_filtered_check)
    ]
  
  
  shared_quantiles_after <- quantile(
    shared_values_after,
    probs = c(
      0,
      0.001,
      0.01,
      0.05,
      0.25,
      0.50,
      0.75,
      0.95,
      1
    ),
    na.rm = TRUE
  )
  
  
  cat("\nShared-position quantiles after filtering:\n")
  print(shared_quantiles_after)
  
  
  # ============================================================
  # 12. TABLE: GENERAL FILTERING SUMMARY
  # ============================================================
  
  filtering_summary <- data.frame(
    Metric = c(
      "Original sequences",
      "Removed sequences",
      "Retained sequences",
      "Percentage removed",
      "Percentage retained",
      "Zero-overlap pairs before filtering",
      "Zero-overlap pairs after filtering",
      "Minimum shared positions before filtering",
      "Minimum shared positions after filtering"
    ),
    
    Value = c(
      n_original,
      n_removed,
      n_retained,
      percentage_removed,
      percentage_retained,
      zero_pairs_before,
      zero_pairs_after,
      min_shared_before,
      min_shared_after
    ),
    
    stringsAsFactors = FALSE
  )
  
  
  # ============================================================
  # 13. TABLE: SHARED-POSITION QUANTILES
  # ============================================================
  
  shared_summary <- data.frame(
    Quantile = names(shared_quantiles_before),
    Before_filtering = as.numeric(
      shared_quantiles_before
    ),
    After_filtering = as.numeric(
      shared_quantiles_after
    ),
    stringsAsFactors = FALSE
  )
  
  
  # ============================================================
  # 14. BUILD GENCLONE USING FILTERED DATA
  # ============================================================
  
  gc_loci <- build_genclone_loci(
    fm_filtered
  )
  
  
  print(gc_loci)
  
  cat("\nNA in genclone tab:\n")
  print(sum(is.na(tab(gc_loci))))
  
  cat("\nDimensions:\n")
  print(dim(tab(gc_loci)))
  
  
  # ============================================================
  # 15. RUN AMOVA
  # ============================================================
  
  amv_loci <- poppr.amova(
    gc_loci,
    ~Time/Pop,
    missing = AMOVA_MISSING_METHOD,
    cutoff = AMOVA_CUTOFF
  )
  
  
  rt_loci <- randtest(
    amv_loci,
    nrepet = N_PERM
  )
  
  
  # ============================================================
  # 16. RETURN RESULTS
  # ============================================================
  
  list(
    final_matrix = fm,
    filtered_matrix = fm_filtered,
    
    filtering_summary = filtering_summary,
    population_summary = population_summary,
    removed_sequences = removed_info,
    zero_overlap_pairs = zero_df,
    shared_summary = shared_summary,
    
    gc_loci = gc_loci,
    amv_loci = amv_loci,
    rt_loci = rt_loci
  )
}
# Run analysis
res_missing <- run_dataset(INPUT_MISSING, convert_N_to_NA = TRUE)

################################################################################
# EXPORT TO EXCEL (all AMOVA + permutations)
################################################################################

wb <- createWorkbook()

add_amova_to_wb(wb, res_missing$amv_loci, res_missing$rt_loci, "missing_loci")


saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)

write.table(res_missing$filtering_summary, file = file.path(OUTPUT_DIR,"filtering_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE)

write.table(res_missing$population_summary, file = file.path(OUTPUT_DIR,"filtering_by_population.tsv"),
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)

removed_sequences <- res_missing$removed_sequences
removed_sequences$IDs <- rownames(removed_sequences)
write.table(removed_sequences, file = file.path(OUTPUT_DIR,"removed_sequences.tsv"),
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)

write.table(res_missing$shared_summary, file = file.path(OUTPUT_DIR,"shared_positions_summar"),
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)

message("✅ Excel written to: ", OUT_XLSX)

################################################################################
# OPTIONAL: Also save AMOVA objects to RDS for reproducibility
################################################################################
saveRDS(res_missing, file.path(OUTPUT_DIR, "missing_loci_amova_objects.rds"))
message("✅ RDS objects saved in: ", OUTPUT_DIR)


