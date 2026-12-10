#!/usr/bin/env Rscript

################################################################################
#
#              salmon_tximport.R
#
# Import Salmon quantification results using tximport
# and generate absolute transcript count matrix
#
################################################################################


# Load libraries
library(tximport)
library(DESeq2)


# Input arguments
args <- commandArgs(trailingOnly = TRUE)

path_in <- args[1]

samples <- c("HED1","HED2","HEE1", "HEE4","HEF3","HEF4","LHED1","LHED2")

# Set Salmon quantification files
files <- file.path(path_in,"01-Salmon", samples, "quant.sf")
names(files) <- samples

# Import Salmon quantification
txi <- tximport(
  files,
  type = "salmon",
  countsFromAbundance = "no",
  txOut = TRUE
)

# Save absolute transcript counts
counts_table <- as.data.frame(txi$counts)

write.table(
  counts_table,
  file = file.path(path_in, "/Salmon_absolute_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)