#!/usr/bin/env Rscript
# 16S rRNA Gene Copy Comparison Script
# Analyzes multiple copies of 16S rRNA genes, accounting for strand orientation

# --- 1. DEPENDENCY MANAGEMENT ---
required_packages <- c("Biostrings", "ggplot2", "reshape2", "viridis")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager")
    }
    BiocManager::install(pkg)
  }
}

library(Biostrings)
library(ggplot2)
library(reshape2)
library(viridis)

# --- 2. CORE FUNCTIONS ---

# Function to get reverse complement
get_reverse_complement <- function(seq_string) {
  seq_obj <- DNAString(seq_string)
  rev_comp <- reverseComplement(seq_obj)
  return(as.character(rev_comp))
}

# Function to calculate pairwise identity
calculate_identity <- function(seq1, seq2) {
  alignment <- pairwiseAlignment(seq1, seq2, type = "global")
  return(pid(alignment))
}

# Function to compare sequences in both orientations
compare_sequences <- function(seq1, seq2, name1, name2) {
  s1 <- as.character(seq1)
  s2 <- as.character(seq2)
  
  # Forward identity
  identity_forward <- calculate_identity(s1, s2)
  
  # Reverse complement identity
  s2_rc <- get_reverse_complement(s2)
  identity_rc <- calculate_identity(s1, s2_rc)
  
  if (identity_rc > identity_forward) {
    return(list(identity = identity_rc, orientation = paste(name2, "(RC)"), is_reverse = TRUE))
  } else {
    return(list(identity = identity_forward, orientation = paste(name2, "(F)"), is_reverse = FALSE))
  }
}

# --- 3. MAIN ANALYSIS FUNCTION ---

analyze_16S_copies <- function(fasta_file) {
  cat("\nReading FASTA file:", fasta_file, "\n")
  
  sequences <- readDNAStringSet(fasta_file)
  n_seqs <- length(sequences)
  
  if(n_seqs < 2) stop("The file must contain at least two sequences for comparison.")
  
  identity_matrix <- matrix(100, nrow = n_seqs, ncol = n_seqs)
  orientation_matrix <- matrix("self", nrow = n_seqs, ncol = n_seqs)
  rownames(identity_matrix) <- colnames(identity_matrix) <- names(sequences)
  
  cat("Performing pairwise comparisons...\n")
  for (i in 1:(n_seqs - 1)) {
    for (j in (i + 1):n_seqs) {
      result <- compare_sequences(sequences[[i]], sequences[[j]], names(sequences)[i], names(sequences)[j])
      
      identity_matrix[i, j] <- identity_matrix[j, i] <- result$identity
      orientation_matrix[i, j] <- result$orientation
      orientation_matrix[j, i] <- if(result$is_reverse) paste(names(sequences)[i], "(RC)") else paste(names(sequences)[i], "(F)")
    }
  }
  
  # Plotting
  melted_matrix <- melt(identity_matrix)
  colnames(melted_matrix) <- c("Seq1", "Seq2", "Identity")
  
  p <- ggplot(melted_matrix, aes(x = Seq1, y = Seq2, fill = Identity)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.1f%%", Identity)), size = 3) +
    scale_fill_viridis(option = "plasma", name = "Identity (%)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "16S rRNA Copy Similarity", x = "", y = "") +
    coord_fixed()
  
  # Saving Outputs
  base_name <- tools::file_path_sans_ext(basename(fasta_file))
  out_dir <- dirname(fasta_file)
  
  ggsave(file.path(out_dir, paste0(base_name, "_plot.png")), p, width = 2500, height = 2500, dpi = 300, units = "px")
  write.csv(identity_matrix, file.path(out_dir, paste0(base_name, "_matrix.csv")))
  
  cat("\nSuccess! Files saved in:", out_dir, "\n")
  return(p)
}

# --- 4. INTERACTIVE FILE SELECTION ---

cat("=== 16S rRNA Gene Copy Comparison Tool ===\n")

args <- commandArgs(trailingOnly = TRUE)

fasta_file <- if (length(args) > 0) {
  args[1]
} else {
  cat("Opening file selection window...\n")
  # Cross-platform file chooser
  if (.Platform$OS.type == "windows") {
    utils::choose.files(caption = "Select FASTA file", multi = FALSE, filters = matrix(c("FASTA files", "*.fasta;*.fa;*.fna"), 1, 2))
  } else {
    file.choose()
  }
}

# Validation and Execution
if (is.null(fasta_file) || fasta_file == "") {
  stop("No file selected. Operation cancelled.")
} else if (!file.exists(fasta_file)) {
  stop("File not found: ", fasta_file)
} else {
  analyze_16S_copies(fasta_file)
}