############ COrrelation between number of mutations and length ################
library(dplyr)

files_path <- list.files("/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/01-Coverage_mm_per_sample/00-Number_bases",full.names = TRUE)

correlation_df <- data.frame()
for (file in files_path){
  
  sample <- strsplit(basename(file),"_")[[1]][1]
  table_correlation <- read.table(file, sep = "\t", header = TRUE)
  table_correlation <- table_correlation %>%
    rowwise() %>%
    mutate(
      mutation_number = sum(
        sapply(c_across(c(mm,del,ins)), function(x) {
          if (is.na(x) || trimws(x) == "") return(0)
          sum(nzchar(trimws(strsplit(as.character(x), ",")[[1]])))
        })
      )
    ) %>%
    ungroup() %>%
    select(SeqID,length,mutation_number)
  
  table_correlation$Sample <- sample
  
  correlation_df <- rbind(correlation_df, table_correlation)
}


cor.test(
  correlation_df$length,
  correlation_df$mutation_number,
  method = "spearman",
  exact = FALSE
)

