# Distribution of gene lengths across loci
# Addresses reviewer request for a summary of gene-length distribution
# (used to argue that individual genes are short and their gene trees
# are therefore individually uninformative).
#
# For coding genes, the true (ungapped) gene length is computed as the
# median number of non-gap sites across the species present in each
# alignment. Gaps are negligible in this data set (median inflation ~1x),
# so this closely tracks the raw alignment width but is a defensible
# "gene length" rather than "alignment length".
#
# Intergenic regions are fixed 1-kb windows by design, so only their
# window width is reported (from the PHYLIP header).
#
# Run from repository root: Rscript ruminants_project/scripts/gene_length_dist.R

library(tidyverse)

coding_dir <- "ruminants_project/data/input_data/6406-phy-tree"
ig_dir     <- "ruminants_project/data/input_data/ig_aln"
out_dir    <- "ruminants_project/outputs"
fig_dir    <- file.path(out_dir, "fig")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Alignment width (n sites) from the first line of a PHYLIP file
phy_width <- function(path) {
  hdr <- readLines(path, n = 1L, warn = FALSE)
  as.integer(strsplit(trimws(hdr), "\\s+")[[1]][2])
}

# True ungapped gene length: median non-gap sites across species that
# carry the gene (all-gap sequences = missing taxa are excluded).
gene_length <- function(path) {
  ln   <- readLines(path, warn = FALSE)
  seqs <- sub("^\\S+\\s+", "", ln[-1])          # drop header, strip taxon names
  ng   <- nchar(gsub("-", "", seqs))            # non-gap length per species
  present <- ng[ng > 0]
  median(present)
}

message("Computing coding gene lengths (ungapped) ...")
coding_files <- list.files(coding_dir, pattern = "\\.phy$", full.names = TRUE)
coding <- tibble(
  dataset = "Coding",
  locus   = sub("\\.(fasta\\.)?phy$", "", basename(coding_files)),
  length  = vapply(coding_files, gene_length, numeric(1))
)

message("Reading intergenic window widths ...")
ig_files <- list.files(ig_dir, pattern = "\\.phy$", full.names = TRUE)
ig <- tibble(
  dataset = "Intergenic",
  locus   = sub("\\.(fasta\\.)?phy$", "", basename(ig_files)),
  length  = vapply(ig_files, phy_width, integer(1))
)

lengths_all <- bind_rows(coding, ig)

# Per-locus lengths (tracked in git so reviewers/server see results without raw alignments)
write_csv(lengths_all, file.path(out_dir, "gene_lengths.csv"))

# Summary statistics per dataset
gene_summary <- lengths_all %>%
  group_by(dataset) %>%
  summarise(
    n       = n(),
    min     = min(length),
    q25     = quantile(length, 0.25),
    median  = median(length),
    mean    = round(mean(length), 1),
    q75     = quantile(length, 0.75),
    max     = max(length),
    sd      = round(sd(length), 1),
    .groups = "drop"
  )
write_csv(gene_summary, file.path(out_dir, "gene_length_summary.csv"))
print(gene_summary)

# Distribution figure (coding genes only; IG regions are fixed 1 kb windows).
# Styled to match the branch-loading figures. Reproducible; not tracked in git.
p <- ggplot(coding, aes(x = length)) +
  geom_histogram(bins = 60, fill = "skyblue", colour = "black") +
  labs(
    x = "Gene length (bp)",
    y = "Number of coding genes",
    title = "Coding gene length distribution"
  ) +
  theme(
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave(file.path(fig_dir, "gene_length_distribution.pdf"), p, width = 8, height = 6)
ggsave(file.path(fig_dir, "gene_length_distribution.jpg"), p, width = 8, height = 6)

message("Done. Wrote gene_lengths.csv, gene_length_summary.csv, and gene_length_distribution.{pdf,jpg}")
