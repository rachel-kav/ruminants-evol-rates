# Build dN/dS (omega) gene trees on INFERRED gene-tree topologies
# ---------------------------------------------------------------------------
# Reviewer #2 asked us to assess the impact of forcing the species topology on
# every gene. The original pipeline fit dN and dS branch lengths onto the fixed
# species tree with ERaBLE (erable -t stand_unroot_rumsptimetr.nwk). Here we
# instead take each gene's own inferred ML topology (the RAxML gene trees from
# the original study, 6406-phy-tree/*.tre) and fit dN and dS branch lengths onto
# THAT topology by non-negative least squares (phangorn::nnls.tree) from the
# same PAML distance matrices. Branch-wise dN/dS then gives an omega tree on the
# inferred topology.
#
# nnls.tree is the direct analogue of the ERaBLE step: least-squares branch
# lengths from a distance matrix, but onto the inferred topology instead of the
# forced species tree. Everything downstream (omega ratio, cleaning, ClockstaRX)
# is unchanged from the original pipeline.
#
# The .tre files carry FULL taxon names (e.g. ForestMuskDeer); the PAML matrices
# carry names truncated to 10 characters (PHYLIP). We reconcile by truncating
# tree tips to 10 chars, dropping tips absent from the matrices, and dropping
# truncation-duplicates (e.g. ForestMuskDeer / ForestMuskDeer2 both -> ForestMusk;
# keep the first). Output trees carry the 10-char names, matching the original
# ERaBLE/ClockstaRX convention.
#
# Outputs (data/*.Rdata is reproducible -> gitignored; summary CSV is tracked):
#   data/dnds_inferred_topology_trees.Rdata  (dntrs_inf, dstrs_inf, dndstrs_inf)
#   outputs/revision/dnds_inferred_topology_summary.csv
#
# Run from repository root:
#   Rscript ruminants_project/scripts/dnds_inferred_topology_trees.R

suppressMessages({
  library(ape)
  library(phangorn)
  library(tidyverse)
})

tre_dir <- "ruminants_project/data/input_data/6406-phy-tree"
dn_dir  <- "ruminants_project/data/dn_mat"
ds_dir  <- "ruminants_project/data/ds_mat"
out_dir <- "ruminants_project/outputs/revision"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- Read an ERaBLE-format distance matrix -> dist object -------------------
# Format: line1 = n matrices; line2 = "<ntax> <weight>"; then ntax rows of
# "<name> d1 d2 ... dntax".
read_erable_mat <- function(path) {
  ln   <- readLines(path, warn = FALSE)
  ntax <- as.integer(strsplit(trimws(ln[2]), "\\s+")[[1]][1])
  rows <- ln[3:(2 + ntax)]
  nm   <- sub("^(\\S+)\\s.*$", "\\1", rows)
  vals <- lapply(strsplit(trimws(rows), "\\s+"), function(x) as.numeric(x[-1]))
  m    <- do.call(rbind, vals)
  rownames(m) <- colnames(m) <- nm
  as.dist(m)
}

# --- Clean an omega (dN/dS) branch-length vector, exactly as dnds_filter.R ---
clean_ratio <- function(r) {
  finite <- r[is.finite(r)]
  if (length(finite) == 0) return(NULL)          # degenerate gene: skip
  mu <- mean(finite)
  r[is.na(r)]       <- mu
  r[is.infinite(r)] <- mu
  r[is.finite(r) & r > 10]   <- 10
  r[is.finite(r) & r < 1e-8] <- 1e-8
  r
}

# --- Fit dN and dS onto a gene's inferred topology, return the three trees ---
fit_gene <- function(gene) {
  tre_path <- file.path(tre_dir, paste0(gene, ".tre"))
  dn_path  <- file.path(dn_dir, gene, "dn_mat.txt")
  ds_path  <- file.path(ds_dir, gene, "ds_mat.txt")
  if (!all(file.exists(tre_path, dn_path, ds_path))) return(NULL)

  tre <- unroot(read.tree(tre_path))
  dn  <- read_erable_mat(dn_path)
  ds  <- read_erable_mat(ds_path)

  common <- intersect(labels(dn), labels(ds))          # taxa present in both matrices
  trunc  <- substr(tre$tip.label, 1, 10)
  keep   <- trunc %in% common & !duplicated(trunc)     # drop absent + truncation-dups
  if (sum(keep) < 4) return(NULL)                       # need >=4 tips to fit

  tre <- keep.tip(tre, tre$tip.label[keep])
  tre$tip.label <- substr(tre$tip.label, 1, 10)

  tips <- tre$tip.label
  dn <- as.dist(as.matrix(dn)[tips, tips])
  ds <- as.dist(as.matrix(ds)[tips, tips])

  tre$edge.length <- NULL
  dnt <- nnls.tree(dn, tre, rooted = FALSE)
  dst <- nnls.tree(ds, tre, rooted = FALSE)
  dnt$edge.length <- pmax(0, dnt$edge.length)          # remove ~1e-16 numerical negatives
  dst$edge.length <- pmax(0, dst$edge.length)

  ratio <- clean_ratio(dnt$edge.length / dst$edge.length)
  if (is.null(ratio)) return(NULL)
  omega <- dnt
  omega$edge.length <- ratio

  list(dn = dnt, ds = dst, omega = omega, ntip = Ntip(tre))
}

# --- Genes with all three inputs present ------------------------------------
genes <- list.dirs(dn_dir, full.names = FALSE, recursive = FALSE)
message("Candidate genes with dN matrices: ", length(genes))

dntrs_inf  <- list()
dstrs_inf  <- list()
dndstrs_inf <- list()
skipped <- character(0)

for (g in genes) {
  res <- tryCatch(fit_gene(g), error = function(e) NULL)
  if (is.null(res)) { skipped <- c(skipped, g); next }
  dntrs_inf[[g]]   <- res$dn
  dstrs_inf[[g]]   <- res$ds
  dndstrs_inf[[g]] <- res$omega
}

class(dntrs_inf)   <- "multiPhylo"
class(dstrs_inf)   <- "multiPhylo"
class(dndstrs_inf) <- "multiPhylo"

message("Fitted omega trees: ", length(dndstrs_inf),
        " | skipped: ", length(skipped))

save(dntrs_inf, dstrs_inf, dndstrs_inf,
     file = file.path("ruminants_project/data", "dnds_inferred_topology_trees.Rdata"))

# --- Tracked summary so reviewers/server see the result without the .Rdata ---
summary_df <- tibble(
  n_candidate   = length(genes),
  n_fitted      = length(dndstrs_inf),
  n_skipped     = length(skipped),
  mean_ntip     = round(mean(vapply(dndstrs_inf, Ntip, integer(1))), 2),
  median_ntip   = median(vapply(dndstrs_inf, Ntip, integer(1))),
  mean_edges    = round(mean(vapply(dndstrs_inf, function(t) length(t$edge.length), integer(1))), 1)
)
write_csv(summary_df, file.path(out_dir, "dnds_inferred_topology_summary.csv"))
print(summary_df)

message("Done. Wrote data/dnds_inferred_topology_trees.Rdata and ",
        "outputs/revision/dnds_inferred_topology_summary.csv")
