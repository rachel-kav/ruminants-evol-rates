library(ape)
library(ClockstaRX)

setwd("/Users/qjs599/Desktop/ruminants")
output_dir <- "ruminants_project/outputs"

load("ruminants_project/data/alltrs.Rdata")
rumsptimetr <- read.tree("ruminants_project/data/rumsptimetr.nwk")
rum_unroot <- unroot(rumsptimetr)

# Clean branch lengths: floor negatives/zeros (needed for log), cap extremes
clean_branches <- function(trees) {
  lapply(trees, function(tree) {
    vals <- tree$edge.length
    vals[!is.finite(vals)] <- 1e-8
    vals[vals <= 0] <- 1e-8
    vals[vals > 10] <- 10
    tree$edge.length <- vals
    tree
  })
}

dntrs <- clean_branches(dntrs)
dstrs <- clean_branches(dstrs)

# Remove outgroup
dntrs_clean <- lapply(dntrs, function(tree) drop.tip(tree, "KillerWhal"))
dstrs_clean <- lapply(dstrs, function(tree) drop.tip(tree, "KillerWhal"))
sptr <- drop.tip(rum_unroot, "KillerWhal")

# dN
crx_dn <- diagnose.clocks(dntrs_clean, sptr,
  ncore = 8, pca = FALSE, mds = FALSE,
  clustering.boot.samps = 100,
  pdf.file = file.path(output_dir, "crx_dn.pdf"),
  log.branches = TRUE)

save(crx_dn, file = file.path(output_dir, "crx_dn.RData"))

# dS
crx_ds <- diagnose.clocks(dstrs_clean, sptr,
  ncore = 8, pca = FALSE, mds = FALSE,
  clustering.boot.samps = 100,
  pdf.file = file.path(output_dir, "crx_ds.pdf"),
  log.branches = TRUE)

save(crx_ds, file = file.path(output_dir, "crx_ds.RData"))
