# ClockstaRX rate decomposition on INFERRED-topology dN/dS (omega) trees
# ---------------------------------------------------------------------------
# Robustness rerun for Reviewer #2: repeats the omega ClockstaRX analysis using
# omega trees fit onto each gene's inferred ML topology (from
# dnds_inferred_topology_trees.R) instead of the forced species topology.
# Mirrors clockstarx_dnds.R so the PC / rate-decomposition structure can be
# compared directly against the published dnds_ratio_clock_analysis.
#
# Long runtime -> intended to run on the server.
#
# Inputs on the server:
#   - scripts + data/rumsptimetr.nwk : arrive via `git pull`
#   - data/dnds_inferred_topology_trees.Rdata : gitignored (~13M), transfer via
#       rsync, e.g. (from the local repo root):
#       rsync -avz ruminants_project/data/dnds_inferred_topology_trees.Rdata \
#             user@server:/path/to/ruminants/ruminants_project/data/
#
# Run from repository root on the server:
#   Rscript ruminants_project/scripts/clockstarx_inferred.R

library(ape)
library(ClockstaRX)

# Run from the directory that contains ruminants_project/ (no setwd needed).
# On the server:
#   cd /home/rachel/rum_rev && Rscript ruminants_project/scripts/clockstarx_inferred.R
output_dir <- "ruminants_project/outputs/revision"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

load("ruminants_project/data/dnds_inferred_topology_trees.Rdata")   # dndstrs_inf
rumsptimetr <- read.tree("ruminants_project/data/rumsptimetr.nwk")

# Remove outgroup, matching clockstarx_dnds.R
dnds_trees <- lapply(dndstrs_inf, function(tree) drop.tip(tree, "KillerWhal"))
class(dnds_trees) <- "multiPhylo"
rumsptimetr_filtered <- drop.tip(rumsptimetr, "KillerWhal")

dnds_inferred_clock_analysis <- diagnose.clocks(
  loctrs = dnds_trees,
  sptr = rumsptimetr_filtered,
  sp.time.tree = TRUE,
  ncore = 10,
  clustering.boot.samps = 5,
  mds = FALSE,
  pdf.file = file.path(output_dir, "dnds_inferred_ncore10_mdsf_b5.clockstarx")
)

save(dnds_inferred_clock_analysis,
     file = file.path(output_dir, "dnds_inferred_clock_analysis.RData"))
