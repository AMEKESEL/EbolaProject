# ==================================================================
# R script: Multi‑strain consensus alignment (Zaire vs Bundibugyo) 
# Displays sequence alignment result in console and saves to file.
# All figures saved as PDF and displayed interactively.
# ==================================================================

# ----------------------------
# 1. Install required packages
# ----------------------------
required_packages <- c("rentrez", "msa", "Biostrings", "ggplot2",
                       "reshape2", "dplyr", "patchwork", "zoo", "pwalign")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg %in% c("msa", "Biostrings", "pwalign")) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    } else {
      install.packages(pkg)
    }
  }
}

library(rentrez)
library(msa)
library(Biostrings)
library(ggplot2)
library(reshape2)
library(dplyr)
library(patchwork)
library(zoo)
library(pwalign)

# ----------------------------
# 2. Define NCBI accessions (3 Zaire, 3 Bundibugyo isoforms)
# ----------------------------
zaire_accessions <- c(
  "NP_066246.1",   # Mayinga
  "P0C773",        # Kikwit‑95
  "AKS39660.1"     # Makona 2014
)

bundibugyo_accessions <- c(
  "YP_003815435.1",   # spike glycoprotein (full GP)
  "YP_003815436.1",   # small secreted glycoprotein (sGP)
  "YP_003815437.1"    # second secreted glycoprotein (ssGP)
)

# ----------------------------
# 3. Fetch sequences from NCBI
# ----------------------------
fetch_sequences <- function(accessions) {
  sequences <- list()
  for (acc in accessions) {
    if (acc == "" || is.null(acc)) next
    for (trial in 1:3) {
      result <- tryCatch({
        search <- entrez_search(db = "protein", term = acc, retmax = 1)
        if (length(search$ids) > 0) {
          fasta <- entrez_fetch(db = "protein", id = search$ids, rettype = "fasta", retmode = "text")
          lines <- strsplit(fasta, "\n")[[1]]
          seq_lines <- lines[!grepl("^>", lines)]
          sequence <- paste(seq_lines, collapse = "")
          sequences[[acc]] <- sequence
          break
        }
      }, error = function(e) {
        if (trial == 3) message(paste("Failed to fetch", acc, "after 3 trials."))
        return(NULL)
      })
      if (!is.null(result)) break
      Sys.sleep(2)
    }
  }
  return(sequences)
}

zaire_sequences <- fetch_sequences(zaire_accessions)
bundibugyo_sequences <- fetch_sequences(bundibugyo_accessions)

cat("\nZaire sequences retrieved:", length(zaire_sequences))
cat("\nBundibugyo sequences retrieved:", length(bundibugyo_sequences))

if (length(zaire_sequences) == 0) stop("No Zaire sequences.")
if (length(bundibugyo_sequences) == 0) stop("No Bundibugyo sequences.")

# ----------------------------
# 4. Helper: Write FASTA
# ----------------------------
write_fasta <- function(seq_list, filepath) {
  seq_list <- seq_list[!sapply(seq_list, is.null)]
  seq_list <- seq_list[sapply(seq_list, function(x) is.character(x) && nchar(x) > 0)]
  if (length(seq_list) == 0) stop("No valid sequences to write.")
  fasta_lines <- unlist(lapply(names(seq_list), function(name) {
    c(paste0(">", name), as.character(seq_list[[name]]))
  }))
  writeLines(fasta_lines, filepath)
}

# ----------------------------
# 5. Multiple sequence alignment per species
# ----------------------------
temp_zaire <- tempfile(fileext = ".fasta")
write_fasta(zaire_sequences, temp_zaire)
aln_zaire <- msa(temp_zaire, method = "ClustalW", type = "protein")
zaire_aln_matrix <- as.matrix(aln_zaire)
zaire_aln_strings <- apply(zaire_aln_matrix, 1, paste, collapse = "")

temp_bund <- tempfile(fileext = ".fasta")
write_fasta(bundibugyo_sequences, temp_bund)
aln_bund <- msa(temp_bund, method = "ClustalW", type = "protein")
bund_aln_matrix <- as.matrix(aln_bund)
bund_aln_strings <- apply(bund_aln_matrix, 1, paste, collapse = "")

# ----------------------------
# 6. Generate consensus sequences (60% majority)
# ----------------------------
get_consensus <- function(aln_strings, threshold = 0.6) {
  if (length(aln_strings) == 1) {
    return(as.character(aln_strings[[1]]))
  }
  mat <- do.call(rbind, lapply(aln_strings, function(x) strsplit(x, "")[[1]]))
  nseq <- nrow(mat)
  npos <- ncol(mat)
  consensus <- character(npos)
  for (i in 1:npos) {
    col <- mat[, i]
    col_nogap <- col[col != "-"]
    if (length(col_nogap) == 0) {
      consensus[i] <- "-"
    } else {
      freq <- table(col_nogap)
      max_count <- max(freq)
      if (max_count / nseq >= threshold) {
        consensus[i] <- names(which.max(freq))
      } else {
        consensus[i] <- "X"
      }
    }
  }
  paste(consensus[consensus != "-"], collapse = "")
}

consensus_zaire <- get_consensus(zaire_aln_strings, threshold = 0.6)
consensus_bund <- get_consensus(bund_aln_strings, threshold = 0.6)

cat("\nConsensus Zaire length:", nchar(consensus_zaire))
cat("\nConsensus Bundibugyo length:", nchar(consensus_bund))

# ----------------------------
# 7. Align the two consensus sequences
# ----------------------------
consensus_aln <- pwalign::pairwiseAlignment(AAString(consensus_zaire), AAString(consensus_bund),
                                            type = "global", substitutionMatrix = "BLOSUM62",
                                            gapOpening = 10, gapExtension = 4)
aln_seq_zaire <- as.character(pattern(consensus_aln))
aln_seq_bund <- as.character(subject(consensus_aln))

zaire_chars <- strsplit(aln_seq_zaire, "")[[1]]
bund_chars <- strsplit(aln_seq_bund, "")[[1]]
valid <- zaire_chars != "-" & bund_chars != "-"
zaire_trim <- zaire_chars[valid]
bund_trim <- bund_chars[valid]
alignment_positions <- seq_along(zaire_trim)

# ----------------------------
# 8. Display the full alignment in console
# ----------------------------
cat("\n\n==========================================")
cat("\nPAIRWISE ALIGNMENT OF CONSENSUS SEQUENCES")
cat("\n==========================================\n")

# Function to print alignment with line breaks
print_alignment <- function(seq1, seq2, name1 = "Zaire", name2 = "Bundibugyo", width = 60) {
  len <- nchar(seq1)
  n_lines <- ceiling(len / width)
  cat("\n")
  for (i in 1:n_lines) {
    start <- (i-1)*width + 1
    end <- min(i*width, len)
    cat(sprintf("%-12s %5d-%5d: %s\n", name1, start, end, substr(seq1, start, end)))
    cat(sprintf("%-12s %5d-%5d: %s\n", name2, start, end, substr(seq2, start, end)))
    # Add a line with markers for mismatches
    seg1 <- substr(seq1, start, end)
    seg2 <- substr(seq2, start, end)
    markers <- sapply(1:nchar(seg1), function(j) {
      if (substr(seg1, j, j) != substr(seg2, j, j)) "|" else " "
    })
    cat(sprintf("%-12s %5s: %s\n", " ", " ", paste(markers, collapse = "")))
    cat("\n")
  }
}

print_alignment(aln_seq_zaire, aln_seq_bund, "Zaire", "Bundibugyo", width = 60)

# Save alignment to a text file
aln_file <- "consensus_alignment.txt"
writeLines(c(">Zaire_consensus", aln_seq_zaire, ">Bundibugyo_consensus", aln_seq_bund), aln_file)
cat("\nFull alignment saved to:", aln_file)

# ----------------------------
# 9. Conservation and identity
# ----------------------------
conservation <- ifelse(zaire_trim == bund_trim, 1, 0)
running_conservation <- zoo::rollmean(conservation, k = min(20, length(conservation)), fill = NA)

identical_positions <- sum(conservation)
total_positions <- length(conservation)
percent_identity <- (identical_positions / total_positions) * 100

cat("\n\n=========================")
cat("\nConsensus comparison results (3 strains each)")
cat("\nTotal ungapped positions:", total_positions)
cat("\nIdentical residues:", identical_positions)
cat("\nPercent identity:", round(percent_identity, 2), "%")
cat("\nVariable positions:", total_positions - identical_positions)

# ----------------------------
# 10. Domain variability
# ----------------------------
domains <- data.frame(
  domain = c("Signal peptide", "Receptor-binding (RBD)", "Glycan cap",
             "Mucin-like", "GP2 fusion", "GP2 HR1", "GP2 HR2", "Transmembrane"),
  start = c(1, 54, 190, 240, 500, 550, 600, 650),
  end   = c(32, 201, 239, 499, 549, 599, 649, 676),
  stringsAsFactors = FALSE
)

domain_stats <- data.frame()
for (i in 1:nrow(domains)) {
  idx <- which(alignment_positions >= domains$start[i] & alignment_positions <= domains$end[i])
  if (length(idx) > 0) {
    mismatches <- sum(zaire_trim[idx] != bund_trim[idx])
    total <- length(idx)
    variability_prop <- mismatches / total
    domain_stats <- rbind(domain_stats,
                          data.frame(Domain = domains$domain[i],
                                     Mismatches = mismatches,
                                     Total_residues = total,
                                     Variability_prop = variability_prop,
                                     stringsAsFactors = FALSE))
  }
}
domain_stats <- na.omit(domain_stats)
domain_stats$Domain <- factor(domain_stats$Domain,
                              levels = domain_stats$Domain[order(domain_stats$Variability_prop)])

cat("\n\n=== Domain variability (consensus) ===\n")
domain_stats_print <- domain_stats
numeric_cols <- sapply(domain_stats_print, is.numeric)
domain_stats_print[numeric_cols] <- lapply(domain_stats_print[numeric_cols], round, 3)
print(domain_stats_print)

# ----------------------------
# 11. Epitope disruption
# ----------------------------
epitopes <- data.frame(
  name = c("2G4", "4F3", "14B6", "6D8", "KZ52", "mAb100", "mAb114", "ADI-15878", "ADI-15942"),
  start = c(54, 130, 360, 44, 509, 56, 65, 190, 200),
  end   = c(70, 140, 370, 55, 520, 62, 71, 210, 210),
  domain = c("RBD", "Glycan cap", "GP2 HR1", "RBD", "GP2", "RBD", "RBD", "Glycan cap", "Glycan cap"),
  stringsAsFactors = FALSE
)

epitope_summary <- data.frame()
for (i in 1:nrow(epitopes)) {
  start_pos <- epitopes$start[i]
  end_pos <- epitopes$end[i]
  idx <- which(alignment_positions >= start_pos & alignment_positions <= end_pos)
  if (length(idx) > 0) {
    mismatches <- sum(zaire_trim[idx] != bund_trim[idx])
    total <- length(idx)
    proportion <- mismatches / total
    epitope_summary <- rbind(epitope_summary,
                             data.frame(Epitope = epitopes$name[i],
                                        Domain = epitopes$domain[i],
                                        Mismatches = mismatches,
                                        Total_residues = total,
                                        Proportion = proportion,
                                        stringsAsFactors = FALSE))
  }
}
epitope_summary <- na.omit(epitope_summary)
epitope_summary$Epitope <- factor(epitope_summary$Epitope,
                                  levels = epitope_summary$Epitope[order(epitope_summary$Proportion)])

cat("\n=== Epitope disruption on consensus sequences ===\n")
epitope_summary_print <- epitope_summary
num_cols <- sapply(epitope_summary_print, is.numeric)
epitope_summary_print[num_cols] <- lapply(epitope_summary_print[num_cols], round, 3)
print(epitope_summary_print)

# =========================================================================
# 12. FIGURE GENERATION
# =========================================================================

# ---- Alignment heatmap (first 200 positions) ----
heatmap_length <- min(200, length(zaire_chars))
heatmap_df <- data.frame(
  Position = rep(1:heatmap_length, 2),
  Strain = rep(c("Zaire consensus", "Bundibugyo consensus"), each = heatmap_length),
  Residue = c(zaire_chars[1:heatmap_length], bund_chars[1:heatmap_length]),
  stringsAsFactors = FALSE
)
aa_colours <- c(
  "A" = "#CCCCCC", "R" = "#3399FF", "N" = "#33CC33", "D" = "#FF3333", "C" = "#FFFF33",
  "Q" = "#66CCFF", "E" = "#FF9933", "G" = "#E6E6E6", "H" = "#CC66FF", "I" = "#999999",
  "L" = "#999999", "K" = "#0066CC", "M" = "#999999", "F" = "#006633", "P" = "#FFCCCC",
  "S" = "#CCFFCC", "T" = "#CCFFCC", "W" = "#993300", "Y" = "#FFCC00", "V" = "#999999",
  "X" = "#FFFFFF", "-" = "#F0F0F0"
)
p_aln <- ggplot(heatmap_df, aes(x = Position, y = Strain, fill = Residue, label = Residue)) +
  geom_tile(color = "white", size = 0.3) +
  geom_text(size = 2.5, color = "black") +
  scale_fill_manual(values = aa_colours, na.value = "white") +
  labs(title = "Glycoprotein consensus alignment (first 200 positions) – 3 strains each",
       x = "Alignment position", y = "", fill = "Amino acid") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
        panel.grid = element_blank(),
        legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold"))

# ---- Conservation plot ----
df_cons <- data.frame(Position = alignment_positions, Conservation = conservation)
smoothed <- data.frame(Position = alignment_positions, RollingMean = running_conservation)
p2 <- ggplot(df_cons, aes(x = Position, y = Conservation)) +
  geom_point(alpha = 0.3, size = 0.5, color = "gray50") +
  geom_line(data = smoothed, aes(y = RollingMean), color = "red", size = 1) +
  geom_rect(data = domains, inherit.aes = FALSE,
            aes(xmin = start, xmax = end, ymin = -0.1, ymax = -0.05),
            fill = "steelblue", alpha = 0.6) +
  geom_text(data = domains, inherit.aes = FALSE,
            aes(x = (start + end)/2, y = -0.15, label = domain),
            angle = 45, hjust = 0, size = 2.5) +
  ylim(-0.2, 1.1) +
  labs(title = "Conservation between Zaire and Bundibugyo GP (3‑strain consensus)",
       x = "Residue position (Zaire numbering)", y = "Identity (1 = conserved, 0 = variable)") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# ---- Domain variability bar plot ----
p3 <- ggplot(domain_stats, aes(x = Domain, y = Variability_prop, fill = Variability_prop)) +
  geom_col(width = 0.7) +
  scale_fill_gradient(low = "lightblue", high = "darkred") +
  coord_flip() +
  labs(title = "Variability per domain (3‑strain consensus)",
       y = "Proportion of variable residues", x = "") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))

# ---- Epitope disruption bar plot ----
p5 <- ggplot(epitope_summary, aes(x = Epitope, y = Proportion, fill = Domain)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0(Mismatches, "/", Total_residues)), vjust = -0.3, size = 3) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Neutralizing epitope disruption (3‑strain consensus)",
       y = "Fraction of residues variable (mismatches)", x = "Epitope name") +
  ylim(0, 1) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "bottom")

# ---- Variability landscape ----
protein_length <- 676
variable_profile <- rep(NA, protein_length)
for (pos in 1:protein_length) {
  idx <- which(alignment_positions == pos)
  if (length(idx) > 0) variable_profile[pos] <- 1 - conservation[idx[1]]
}
smooth_var <- zoo::rollmean(variable_profile, k = 10, fill = NA)
df_profile <- data.frame(Position = 1:protein_length, Smoothed = smooth_var)
p6 <- ggplot(df_profile, aes(x = Position, y = Smoothed)) +
  geom_area(fill = "tomato", alpha = 0.5) +
  geom_line(color = "darkred", size = 0.8) +
  geom_rect(data = domains, inherit.aes = FALSE,
            aes(xmin = start, xmax = end, ymin = -0.05, ymax = -0.02),
            fill = "gray30", alpha = 0.8) +
  geom_text(data = domains, inherit.aes = FALSE,
            aes(x = (start + end)/2, y = -0.12, label = domain),
            angle = 45, hjust = 0, size = 2.2) +
  ylim(-0.15, 1.05) +
  labs(title = "Glycoprotein variability landscape (3‑strain consensus, 10‑residue smoothing)",
       x = "Residue position", y = "Variability (1 - conservation)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# ---- Combined panel ----
combined <- (p2 + p3) / (p5 + p6) + plot_annotation(tag_levels = "A")

# =========================================================================
# 13. DISPLAY FIGURES INTERACTIVELY
# =========================================================================
cat("\n========================================================\n")
cat("Displaying Glycoprotein Alignment Heatmap\n")
print(p_aln)
invisible(readline(prompt = "Press [Enter] to continue..."))

cat("\nDisplaying Conservation plot\n")
print(p2)
invisible(readline(prompt = "Press [Enter] to continue..."))

cat("\nDisplaying Domain variability\n")
print(p3)
invisible(readline(prompt = "Press [Enter] to continue..."))

cat("\nDisplaying Epitope disruption\n")
print(p5)
invisible(readline(prompt = "Press [Enter] to continue..."))

cat("\nDisplaying Variability landscape\n")
print(p6)
invisible(readline(prompt = "Press [Enter] to display the combined panel..."))

cat("\nDisplaying Combined Panel\n")
print(combined)

# =========================================================================
# 14. SAVE FIGURES AS PDF
# =========================================================================
ggsave("Figure0_glycoprotein_alignment_heatmap_3strains.pdf", p_aln, width = 12, height = 4, device = "pdf")
ggsave("Figure1_conservation_plot_3strains.pdf", p2, width = 10, height = 5, device = "pdf")
ggsave("Figure2_domain_variability_3strains.pdf", p3, width = 6, height = 4, device = "pdf")
ggsave("Figure3_epitope_disruption_3strains.pdf", p5, width = 8, height = 5, device = "pdf")
ggsave("Figure4_variability_landscape_3strains.pdf", p6, width = 10, height = 5, device = "pdf")
ggsave("Figure5_combined_panel_3strains.pdf", combined, width = 14, height = 10, device = "pdf")

cat("\nAll figures saved as PDF files in the current working directory.\n")
cat("\nAlignment text saved to consensus_alignment.txt\n")

# ----------------------------
# 15. Clean up
# ----------------------------
file.remove(temp_zaire, temp_bund)
cat("\nAll analyses complete.\n")