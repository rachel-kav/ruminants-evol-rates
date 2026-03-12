setwd("/Users/qjs599/Desktop/ruminants")

library(ape)
library(tidyverse)
library(readr)
library(mice)

load("ruminants_project/data/clockstarx_results/dndsclock_6.10.RData")
load("ruminants_project/data/clockstarx_results/crxig_25.11.RData")
load("ruminants_project/data/clockstarx_results/crx_dn.RData")
load("ruminants_project/data/clockstarx_results/crx_ds.RData")
load("ruminants_project/data/trs.Rdata")
log_bio_traits <- read_csv("ruminants_project/data/traits/log_bio_traits_modif.csv", n_max = 51)[, 1:8]
source("ruminants_project/scripts/process_clocks.R")
source("ruminants_project/scripts/process_traits.R")

cl_rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")

output_dir <- "ruminants_project/outputs/PC/"

# ============================================================
# RATE-LEVEL IMPUTATION
# ============================================================

# Column renaming: traits from log_bio_traits are already log-transformed
# (except Chromosome_number which stays raw). Rate is logged below.
log_rename <- c(
  "Body_size_g"          = "log_Body_size_g",
  "Generation_time_years" = "log_Generation_time_years",
  "Longevity_years"      = "log_Longevity_years",
  "Heterozygosity"       = "log_Heterozygosity",
  "Group_size_mean"      = "log_Group_size_mean",
  "Body_size_ratio"      = "log_Body_size_ratio",
  "rate"                 = "log_rate"
)

rename_logged_cols <- function(df) {
  for (old_name in names(log_rename)) {
    if (old_name %in% colnames(df)) {
      colnames(df)[colnames(df) == old_name] <- log_rename[[old_name]]
    }
  }
  df
}

# --- dN/dS traits ---
cat("=== Imputing dN/dS traits ===\n")
dnds_traits <- process_clock_analysis(
  data = crxdnds,
  bio_traits = log_bio_traits,
  phylo_tree = crxdnds$median.clock.tree
)
dnds_traits$rate <- log(dnds_traits$rate)
dnds_traits <- mice(dnds_traits, method = method_vector, m = 5, seed = 123)
dnds_traits_imp <- complete(dnds_traits, action = 5)
dnds_traits_imp <- rename_logged_cols(dnds_traits_imp)
write.csv(dnds_traits_imp, file = "ruminants_project/data/dnds_traits_imp.csv")

# --- IG traits ---
cat("=== Imputing IG traits ===\n")
ig_traits <- process_clock_analysis(
  data = crxig,
  bio_traits = log_bio_traits,
  phylo_tree = crxig$median.clock.tree
)
ig_traits$rate <- log(ig_traits$rate)
ig_traits <- mice(ig_traits, method = method_vector, m = 5, seed = 123)
ig_traits_imp <- complete(ig_traits, action = 5)
ig_traits_imp <- rename_logged_cols(ig_traits_imp)
write.csv(ig_traits_imp, file = "ruminants_project/data/ig_traits_imp.csv")

# --- dN traits ---
cat("=== Imputing dN traits ===\n")
dn_traits <- process_clock_analysis(
  data = crx_dn,
  bio_traits = log_bio_traits,
  phylo_tree = crx_dn$median.clock.tree
)
dn_traits$rate <- log(dn_traits$rate)
dn_traits <- mice(dn_traits, method = method_vector, m = 5, seed = 123)
dn_traits_imp <- complete(dn_traits, action = 5)
dn_traits_imp <- rename_logged_cols(dn_traits_imp)
write.csv(dn_traits_imp, file = "ruminants_project/data/dn_traits_imp.csv")

# --- dS traits ---
cat("=== Imputing dS traits ===\n")
ds_traits <- process_clock_analysis(
  data = crx_ds,
  bio_traits = log_bio_traits,
  phylo_tree = crx_ds$median.clock.tree
)
ds_traits$rate <- log(ds_traits$rate)
ds_traits <- mice(ds_traits, method = method_vector, m = 5, seed = 123)
ds_traits_imp <- complete(ds_traits, action = 5)
ds_traits_imp <- rename_logged_cols(ds_traits_imp)
write.csv(ds_traits_imp, file = "ruminants_project/data/ds_traits_imp.csv")

filter_dnds_traits <- dnds_traits_imp[, !names(dnds_traits_imp) %in% "Chromosome_number"]
write.csv(filter_dnds_traits, file = "ruminants_project/data/filter_dnds_traits.csv")

# ============================================================
# PC LOADINGS IMPUTATION
# ============================================================

# Renaming for PC datasets (traits are logged, Loadings get signed-log)
log_rename_pc <- c(
  "Body_size_g"          = "log_Body_size_g",
  "Generation_time_years" = "log_Generation_time_years",
  "Longevity_years"      = "log_Longevity_years",
  "Heterozygosity"       = "log_Heterozygosity",
  "Group_size_mean"      = "log_Group_size_mean",
  "Body_size_ratio"      = "log_Body_size_ratio",
  "Loadings"             = "log_Loadings"
)

rename_logged_cols_pc <- function(df) {
  for (old_name in names(log_rename_pc)) {
    if (old_name %in% colnames(df)) {
      colnames(df)[colnames(df) == old_name] <- log_rename_pc[[old_name]]
    }
  }
  df
}

# --- dN/dS PCs (6 PCs) ---
cat("=== Imputing dN/dS PC loadings ===\n")
for (pc in paste0("PC", 1:6)) {
  df <- process_traits(
    data = crxdnds,
    bio_traits_data = log_bio_traits,
    pc_column = pc
  )
  df$Loadings <- sign(df$Loadings) * log1p(abs(df$Loadings))
  df_imp <- mice(df, method = method_vector, m = 5, seed = 123)
  df_complete <- complete(df_imp, action = 5)
  df_complete$Species <- log_bio_traits$Species
  df_complete <- rename_logged_cols_pc(df_complete)
  write.csv(df_complete, file = paste0(output_dir, pc, "_imputed_dataset.csv"), row.names = FALSE)
  cat("  Finished", pc, "\n")
}

# --- IG PCs (4 PCs) ---
cat("=== Imputing IG PC loadings ===\n")
for (pc in paste0("PC", 1:4)) {
  df <- process_traits(
    data = crxig,
    bio_traits_data = log_bio_traits,
    pc_column = pc
  )
  df$Loadings <- sign(df$Loadings) * log1p(abs(df$Loadings))
  df_imp <- mice(df, method = method_vector, m = 5, seed = 123)
  df_complete <- complete(df_imp, action = 5)
  df_complete$Species <- log_bio_traits$Species
  df_complete <- rename_logged_cols_pc(df_complete)
  write.csv(df_complete, file = paste0(output_dir, pc, "_imputed_ig.csv"), row.names = FALSE)
  cat("  Finished", pc, "\n")
}

cat("\n=== ALL IMPUTATION DONE ===\n")
