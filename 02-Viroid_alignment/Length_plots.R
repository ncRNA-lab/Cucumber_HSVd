#!/usr/bin/env Rscript

#############################
# Post-BBmerge length distribution
# - Reads multiple FASTQ files
# - Extracts sequence lengths per sample
# - Computes length frequency per sample
# - Plots length distributions (one facet per sample)
#############################

suppressPackageStartupMessages({
  library(argparse)
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(ShortRead)
})

#########################
# Function: read FASTQ as a data.frame
#########################
read_fastq_as_table <- function(fastq_file) {

  fq <- readFastq(fastq_file)

  data.frame(
    id       = as.character(id(fq)),
    sequence = as.character(sread(fq)),
    stringsAsFactors = FALSE
  )
}

#########################
# Argument parsing
#########################

parser <- ArgumentParser(
  description = "Compute and plot BBmerge read length distribution per sample."
)

parser$add_argument(
  "--input_dir",
  required = TRUE,
  help = "Directory containing merged FASTQ files."
)

parser$add_argument(
  "--output_png",
  required = TRUE,
  help = "Path to the output PNG file for the length distribution plot."
)

parser$add_argument(
  "--pattern",
  default = "^HE[DEF].*\\.fastq$",
  help = "Filename pattern (regular expression) to select FASTQ files. Default: '^HE[DEF].*\\.fastq$'"
)

args <- parser$parse_args()

input_dir  <- args$input_dir
output_png <- args$output_png
file_pattern <- args$pattern

#########################
# Locate FASTQ files
#########################

fastq_files <- list.files(
  input_dir,
  pattern = file_pattern,
  full.names = TRUE
)

stopifnot(length(fastq_files) > 0)

#########################
# Read each sample and attach metadata
#########################

read_one_sample <- function(f) {
  fastq_df  <- read_fastq_as_table(f)
  file_base <- basename(f)
  sample_id <- strsplit(file_base, "\\.")[[1]][1]
  fastq_df$Sample <- sample_id
  fastq_df
}

# Combine all samples into one table
replicates_table <- map_dfr(fastq_files, read_one_sample)

# Compute read length
replicates_table$read_length <- nchar(as.character(replicates_table$sequence))

#########################
# Length frequency per sample
#########################

length_frequency_table <- replicates_table %>%
  group_by(Sample, read_length) %>%
  summarise(frequency = n(), .groups = "drop")
write.table(length_frequency_table, file = paste0(output_png,".tsv"), sep = "\t", col.names = TRUE,row.names = FALSE)
#########################
# Plot
#########################
length_frequency_table
p <- ggplot(length_frequency_table, aes(x = read_length, y = frequency)) +
  geom_bar(stat = "identity", fill = "#440154") +
  facet_wrap(~ Sample) +
  theme_bw() +
  labs(
    title = "BBmerge length distribution",
    x = "Sequence length (nt)",
    y = "Number of reads"
  )

#########################
# Save plot
#########################

png(paste0(output_png,".png"), res = 300, width = 3000, height = 1500)
print(p)
dev.off()

#########################
# Length frequency per sample
#########################
length_frequency_table <- replicates_table %>%
  group_by(Sample, read_length) %>%
  summarise(frequency = n(), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(
    proportion = frequency / sum(frequency),
    percentage = proportion * 100
  ) %>%
  ungroup()
write.table(length_frequency_table, file = paste0(output_png,"_per.tsv"), sep = "\t", col.names = TRUE, row.names = FALSE)
#########################
# Plot
#########################
length_frequency_table
p <- ggplot(length_frequency_table,
            aes(x = read_length, y = percentage)) +
  geom_bar(stat = "identity", fill = "#440154") +
  facet_wrap(~ Sample) +
  theme_bw() +
  labs(
    title = "BBmerge length distribution",
    x = "Sequence length (nt)",
    y = "Reads (%)"
  )
library(scales)

p <- p +
  scale_y_continuous(labels = percent_format(scale = 1))

#########################
# Save plot
#########################

svg(paste0(output_png,"_per.svg"), res = 300, width = 3000, height = 1500)
print(p)
dev.off()