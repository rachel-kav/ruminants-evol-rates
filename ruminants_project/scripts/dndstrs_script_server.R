# formerly dndstrs_script_6.10.R
#
# PROVENANCE: this script produced data/clockstarx_results/dndsclock_6.10.RData,
# the omega (dN/dS) ClockstaRX decomposition used throughout the manuscript.
# That object is ~17 MB and is gitignored; it is archived on Zenodo (see README).
# Note clockstarx_dnds.R is a separate, earlier run (29.07.25) that is not used
# downstream — impute_traits.R, dnds_branch_loadings.R, rates_de.R, violin_rates.R
# and fanconi_heatmap.R all read dndsclock_6.10.RData.
library(ape)
library(tidyverse)
library(phylolm)
library(ClockstaRX)

setwd("/Users/qjs599/Desktop/ruminants")
output_dir <- "ruminants_project/outputs/trs_outputs"

ruminants_trees <- load("ruminants_project/data/alltrs.Rdata")
rumsptimetr <- read.tree("ruminants_project/data/rumsptimetr.nwk")
rum_unroot <- unroot(rumsptimetr)

dndstrs <- dntrs
for (i in seq_along(dndstrs)) {
  # Divide edge lengths
  dndstrs[[i]]$edge.length <- dntrs[[i]]$edge.length / dstrs[[i]]$edge.length
  
  # Clean up edge lengths
  vals <- dndstrs[[i]]$edge.length
  
  # Replace NA/Inf with mean of finite values (fallback = 1e-8)
  if (any(!is.finite(vals))) {
    finite_vals <- vals[is.finite(vals)]
    replacement <- if (length(finite_vals) > 0) mean(finite_vals) else 1e-8
    vals[!is.finite(vals)] <- replacement
  }
  
  # Apply caps and floors
  vals[vals > 10]   <- 10
  vals[vals < 1e-8] <- 1e-8
  
  dndstrs[[i]]$edge.length <- vals
}

save(rumsptimetr, dndstrs, file="/home/rachel/ruminants_paml/clockstarx/data/trs.Rdata")

#remove outgroup
dndstrs <- lapply(dndstrs, function(tree) {
    drop.tip(tree, "KillerWhal")  })
sptr <- drop.tip(rum_unroot, "KillerWhal")


crxdnds <- diagnose.clocks(dndstrs, sptr, ncore=8, clustering.boot.samps=100, pdf.file="crx_dnds.6.10.pdf", log.branches = T)

save(crxdnds, file = file.path(output_dir, "dndsclock_6.10.RData"))

