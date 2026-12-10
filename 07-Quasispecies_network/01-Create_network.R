##############################################################################
# MUTATIONAL NETWORK WITH IGRAPH
#
# Logic:
#
# - Each unique mutational pattern is a node.
# - k = number of mutation EVENTS:
#       insertion = 1
#       deletion  = 1
#       mismatch  = 1
#
# - The network is UNDIRECTED.
#
# - To decide which nodes are connected, a "parent-like" compatibility
#   criterion is used:
#
#     * all mismatches of the simpler node must exist in the complex node
#     * all deletions of the simpler node must exist in the complex node
#     * insertions must occur at the same position
#     * the insertion sequence of the simpler node must be a subsequence
#       of the insertion sequence of the complex node
#
#       Example:
#
#           120:UUA  -> 120:UUAA     compatible
#           120:UUA  -> 120:G        NOT compatible
#
# - Among all compatible simpler nodes, connect to ALL nodes having
#   the minimum mutational distance.
##############################################################################


library(tidyverse)
library(igraph)

##############################################################################
# HELPER FUNCTIONS
##############################################################################

# Split comma-separated columns
split_vec <- function(x) {
  
  if (is.null(x) || length(x) == 0 || is.na(x) ||trimws(as.character(x)) == "") {return(character(0))}
  
   str_trim(str_split( as.character(x), ",", simplify = FALSE)[[1]])
}



# Check whether sequence A is a subsequence of sequence B
is_insertion_extension <- function(candidate, child) {
  grepl(candidate, child, fixed = TRUE)
}


# Create the mutational state of one sequence
make_state <- function(ins,ins_base,del,mm, mm_base_change) {
  
  # Insertions
  ins_pos <- split_vec(ins)
  ins_seq <- split_vec(ins_base)
  
  if (length(ins_pos) != length(ins_seq)) {
    stop(
      "Different number of insertion positions and insertion sequences:\n",
      "ins = ", ins, "\n",
      "ins_base = ", ins_base)}
  
  if (length(ins_pos) > 0) {insertions <- setNames(toupper(ins_seq),ins_pos)} else {insertions <- character(0)}
  
  # Deletions
  del_pos <- split_vec(del)
  deletions <- if (length(del_pos) > 0) {paste0("del@", del_pos)} else {character(0)}
  
  # Mismatches
  mm_pos <- split_vec(mm)
  mm_bc  <- split_vec(mm_base_change)
  
  if (length(mm_pos) != length(mm_bc)) {
    stop(
      "Different number of mismatch positions and base changes:\n",
      "mm = ", mm, "\n",
      "mm_base_change = ", mm_base_change)}
  
  mismatches <- if (length(mm_pos) > 0) {paste0("mm@",mm_pos,"_",toupper(mm_bc))} else {character(0)}
  
  list(ins = insertions,del = deletions, mm  = mismatches)
}

# Number of mutation EVENTS (k)
mutation_count <- function(state) {
  length(state$ins) + length(state$del) + length(state$mm)
  }

# Mutation complexity
mutation_complexity <- function(state) {
  insertion_bases <- if (length(state$ins) > 0) {sum(nchar(state$ins))} else {0}
  insertion_bases + length(state$del) + length(state$mm)
  }

# Used to identify identical mutational patterns.
state_signature <- function(state) {
  ins_tokens <- if (length(state$ins) > 0) {
    paste0("ins@", names(state$ins), "_", state$ins)
    
  } else {
    
    character(0)
  }
  
  tokens <- c(ins_tokens,state$del,state$mm)

  paste(sort(tokens),collapse = ";")
}

# Used to create simple ids (mm_base|del|ins_base)
state_id <- function(state) {
  # Mismatches
  mm_ids <- if (length(state$mm) > 0) {
    sub("^mm@", "", state$mm)
  } else {
    character(0)
  }
  
  # Deletions
  del_ids <- if (length(state$del) > 0) {
    sub("^del@", "", state$del)
  } else {
    character(0)
  }
  
  # Insertions
  ins_ids <- if (length(state$ins) > 0) {
    paste0(
      names(state$ins),
      "_",
      state$ins
    )
  } else {
    character(0)
  }
  
  mm_part  <- paste(mm_ids, collapse = ",")
  del_part <- paste(del_ids, collapse = ",")
  ins_part <- paste(ins_ids, collapse = ",")

  paste(mm_part,del_part,ins_part, sep = "|")
}

# Used to create consensus name
state_name <- function(state) {
  # Mismatches
  mm_ids <- if (length(state$mm) > 0) {
    sub("^mm@", "", state$mm)
  } else {
    character(0)
  }
  
  # Deletions
  del_ids <- if (length(state$del) > 0) {
    sub("^del@", "", state$del)
  } else {
    character(0)
  }
  
  # Insertions
  ins_ids <- if (length(state$ins) > 0) {
    paste0(
      names(state$ins),
      "_",
      state$ins
    )
  } else {
    character(0)
  }
  # Format mismatches: 100_A>G -> 100A>G
  mm_ids <- gsub("_", "", mm_ids)
  
  # Format insertions: 101_UG -> 101insUG
  ins_ids <- sub("_", "ins", ins_ids)
  
  # Group and format consecutive deletions
  if (length(del_ids) > 0) {
    
    del_pos <- sort(unique(as.integer(del_ids)))
    
    del_groups <- split(
      del_pos,
      cumsum(c(TRUE, diff(del_pos) != 1))
    )
    
    del_ids <- vapply(del_groups, function(x) {
      if (length(x) == 1) {
        paste0(x, "del")
      } else {
        paste0(min(x), "_", max(x), "del")
      }
    }, character(1))
  }
  
  # Combine all mutation types
  mut_ids <- c(mm_ids, del_ids, ins_ids)
  
  # Extract numerical positions
  mut_pos <- as.integer(sub("^([0-9]+).*", "\\1", mut_ids))
  
  # Sort mutations by numerical position
  mut_ids <- mut_ids[order(mut_pos)]
  
  # Generate consensus name
  paste0("[", paste(mut_ids, collapse = ";"), "]")
}

# Determine whether candidate can be considered a simpler compatible state of child.
is_compatible <- function(candidate, child) {
  # Mismatches in candidate must also exist in child
  if (!all(candidate$mm %in% child$mm)) {
    return(FALSE)
  }
  
  # Deletions in candidate must also exist in child
  if (!all(candidate$del %in% child$del)) {
    return(FALSE)
  }

  # Insertions
  if (length(candidate$ins) > 0) {
    
    candidate_positions <- names(candidate$ins)
    child_positions     <- names(child$ins)
    
    # All insertion positions must be present in child
    if (!all(candidate_positions %in% child_positions)) {
      return(FALSE)
    }
    
    # At the same position, the candidate insertion must be compatible
    # with the longer/more complex insertion.
    for (pos in candidate_positions) {
      
      seq_candidate <- candidate$ins[[pos]]
      seq_child     <- child$ins[[pos]]
      
      if (!is_insertion_extension(seq_candidate, seq_child)) {
        return(FALSE)
      }
    }
  }
  TRUE
}

# MUTATIONAL DISTANCE
mutation_distance <- function(a, b) {
  # Mismatches
  d_mm <- length(b$mm) - length(a$mm)

  # Deletions
  d_del <- length(b$del) - length(a$del)
  
  # Insertions
  positions <- union(names(a$ins), names(b$ins))
  d_ins <- 0
  
  for (pos in positions) {
    
    seq_b <- b$ins[[pos]]
    
    # Position already present in candidate
    if (pos %in% names(a$ins)) {
      seq_a <- a$ins[[pos]]
      d_ins <- d_ins + (nchar(seq_b) - nchar(seq_a))
    } else {
      # New insertion present only in b
      d_ins <- d_ins + nchar(seq_b)
    }
  }
  # Total distance
  d_mm + d_del + d_ins
}


##############################################################################
# PROCESS DATA
##############################################################################
  
infile <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/02-Putative_haplotypes/Unique_changes_longread_rnase.tsv"
out_dir <- "/home/marnuesa/Documentos/Cucumber_HSVd/Results/06-Network_igraph"
  
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Read table
haplotypes_table <- read.table(
    infile,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

# Abundance
haplotypes_table_ab <- haplotypes_table %>%
    mutate(abundance = rowSums(
        across(
          c(
            HED1,
            HED2,
            HEE1,
            HEE4,
            HEF3,
            HEF4)), na.rm = TRUE))
  
# Build states
haplotypes_table_ab$state <- pmap(
    list(
      haplotypes_table_ab$ins,
      haplotypes_table_ab$ins_base,
      haplotypes_table_ab$del,
      haplotypes_table_ab$mm,
      haplotypes_table_ab$mm_base_change), make_state)
  
# k, complexity and signature
haplotypes_table_extra <- haplotypes_table_ab %>%
  mutate(
    k = map_int(state,mutation_count),
    complexity = map_int(state, mutation_complexity),
    signature = map_chr(state, state_signature),
    IDs = map_chr(state, state_id),
    names = map_chr(state, state_name))

correspondence_name <- haplotypes_table_extra[,c("IDs","names")]

write.table(correspondence_name,file = file.path(out_dir,"correspondence_names.tsv"),sep = "\t",
    row.names = FALSE,
    quote = FALSE)

# BUILD EDGES
# For every node:
# 1. Search states with lower complexity.
# 2. Keep only compatible states.
# 3. Calculate mutational distance.
# 4. Find minimum distance.
# 5. Connect to ALL candidates at that minimum distance.
edges <- map_dfr(
    seq_len(nrow(nodes)),
    
    function(i) {
      
      child_state <- nodes$state[[i]]
      
      if (nodes$complexity[i] == 0) {
        return(NULL) }

      # Candidate nodes must be simpler
      candidate_idx <- which(nodes$complexity < nodes$complexity[i])
      
      if (length(candidate_idx) == 0) {
        return(NULL)}
  
      # Compatibility
      compatible <- map_lgl(
        candidate_idx, function(j) {
          is_compatible(nodes$state[[j]], child_state)})
      
      candidate_idx <- candidate_idx[compatible]
      
      if (length(candidate_idx) == 0 ) {
        return(NULL) }
      
      # Mutational distance
      distances <- map_dbl(
        candidate_idx,
        function(j) {mutation_distance(nodes$state[[j]],child_state)}
        )

      # Minimum distance
      min_distance <- min(distances)

      # Keep ALL nodes at the minimum distance.
      best_idx <- candidate_idx[distances == min_distance]
      
      best_distance <- distances[distances == min_distance]
      
      tibble(
        from = nodes$IDs[best_idx],
        to = nodes$IDs[i],
        distance = best_distance) } )

# CREATE IGRAPH NETWORK
vertices <- nodes %>%
    select(IDs,abundance, k, complexity)

g <- graph_from_data_frame(d = edges, directed = FALSE, vertices = vertices)

# EXPORT TABLES
nodes_export <- nodes %>%
    select(IDs, abundance,  k, complexity,names) %>%
    mutate(
      degree = degree(g,v = IDs),
      mutation_group = case_when(
          complexity == 1 ~ "1",
          complexity == 2 ~ "2",
          complexity == 3 ~ "3",
          complexity == 4 ~ "4",
          complexity == 5 ~ "5",
          complexity > 5  ~ ">5",
          TRUE   ~ "0"
        ),
      log_abundance = log1p(abundance))
  
  
write.table( nodes_export,file = file.path(out_dir,"nodes.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

write.table(edges, file = file.path(out_dir,"edges.tsv" ),sep = "\t",
    row.names = FALSE,
    quote = FALSE)

# SAVE IGRAPH OBJECT
saveRDS(g, file = file.path( out_dir, "network_igraph.rds"))
  