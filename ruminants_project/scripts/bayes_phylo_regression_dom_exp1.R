#!/usr/bin/env Rscript
# =============================================================================
# Bayesian Phylogenetic Regression — Ruminants Project (WITH DOMESTICATION)
# exponential(1) sigma prior
# =============================================================================
# Rate-level and PC-level Bayesian regressions with Domesticated predictor.
#
# This version INCLUDES Domesticated as a predictor for comparison with the
# main models. Results should be interpreted cautiously given n=5, 4/5 bovids.
#
# Differs from bayes_phylo_regression_dom.R only in sigma prior:
#   student_t(3, 0, 10) → exponential(1)
# Outputs saved to domestication_bayes_exp1/ to keep separate from original.
# =============================================================================

# ── Section 0: Configuration ─────────────────────────────────────────────────

library(brms)
library(ape)
library(cmdstanr)
library(future)
library(furrr)
library(dplyr)
library(ggplot2)
library(bayestestR)

options(brms.backend = "rstan")

SEED        <- 123
BASE_DIR    <- "ruminants_project"
DATA_DIR    <- file.path(BASE_DIR, "data")
OUTPUT_DIR  <- file.path(BASE_DIR, "outputs")
BAYES_DIR   <- file.path(OUTPUT_DIR, "domestication_bayes_exp1")
PC_DIR      <- file.path(OUTPUT_DIR, "domestication_bayes_exp1", "PC")

dir.create(BAYES_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PC_DIR,    showWarnings = FALSE, recursive = TRUE)

n_workers <- max(1, floor(parallel::detectCores() / 4))
plan(multisession, workers = n_workers)

log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste0(...))
  message(msg)
}

log_msg("Configuration complete. Workers: ", n_workers, ", Seed: ", SEED)


# ── Section 1: Prior specification ───────────────────────────────────────────

priors_main <- c(
  prior(double_exponential(0, 0.5), class = "b"),
  prior(double_exponential(0, 0.5), class = "Intercept"),
  prior(student_t(3, 0, 1),         class = "sd", group = "phylo"),
  prior(exponential(1),             class = "sigma")
)

# PC-level priors: wider Laplace scale (loadings are noisier than composite rates)
priors_pc <- c(
  prior(double_exponential(0, 1), class = "b"),
  prior(double_exponential(0, 1), class = "Intercept"),
  prior(student_t(3, 0, 1),      class = "sd", group = "phylo"),
  prior(exponential(1),          class = "sigma")
)


# ── Section 2: MCMC settings ────────────────────────────────────────────────

mcmc_settings <- list(
  iter = 50000, warmup = 25000, thin = 2, chains = 4,
  control = list(adapt_delta = 0.999, max_treedepth = 15),
  init = 0, seed = SEED
)


# ── Section 3: Data preparation ─────────────────────────────────────────────

log_msg("Loading data and phylogeny...")

# Phylogenetic tree
load(file.path(DATA_DIR, "trs.Rdata"))  # loads rumsptimetr
cl_rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")
V <- ape::vcv.phylo(cl_rumsptimetr, corr = TRUE)

log_msg("Phylo matrix condition number: ", round(kappa(V), 1))
eigenvalues <- eigen(V, only.values = TRUE)$values
if (any(eigenvalues < 0)) {
  log_msg("WARNING: Negative eigenvalues — applying nearPD correction")
  V <- as.matrix(Matrix::nearPD(V, corr = TRUE)$mat)
}

# Traits (with Domesticated) — raw column names as they appear in imputed CSVs
trait_cols <- c("Body_size_g", "Generation_time_years", "Longevity_years",
                "Chromosome_number", "Heterozygosity", "Group_size_mean",
                "Body_size_ratio", "Domesticated")

# Helper: prepare rate-level data
prepare_rate_data <- function(csv_path, V_mat) {
  d <- read.csv(csv_path)
  rownames(d) <- d$X
  d$phylo <- d$X

  # Create binary domestication variable FIRST
  domesticates <- c("goat", "Sheep", "Yak", "Cattle", "Reindeer")
  d$Domesticated <- ifelse(d$X %in% domesticates, 1, 0)

  log_msg("  Domesticated species: ", sum(d$Domesticated), " / ", nrow(d))

  # Scale ONLY continuous traits (already log-transformed in CSV, except Chromosome_number)
  continuous_traits <- c("Body_size_g", "Generation_time_years", "Longevity_years",
                         "Chromosome_number", "Heterozygosity", "Group_size_mean",
                         "Body_size_ratio")
  log_prefixed <- c("log_Body_size_g", "log_Generation_time_years", "log_Longevity_years",
                     "Chromosome_number", "log_Heterozygosity", "log_Group_size_mean",
                     "log_Body_size_ratio")

  if (all(log_prefixed %in% colnames(d))) {
    d[continuous_traits] <- d[log_prefixed]
  }
  d[continuous_traits] <- scale(d[continuous_traits])

  # Keep Domesticated as 0/1 (DO NOT SCALE)
  rate_col <- if ("log_rate" %in% colnames(d)) "log_rate" else "rate"
  d$log_rate <- scale(d[[rate_col]])[, 1]

  shared <- intersect(rownames(d), rownames(V_mat))
  d <- d[shared, , drop = FALSE]
  V_sub <- V_mat[shared, shared]
  list(data = d, V = V_sub)
}

# Helper: prepare PC-level data
prepare_pc_data <- function(csv_path, V_mat) {
  df <- read.csv(csv_path)
  rownames(df) <- df$Species
  df$phylo <- df$Species

  # Create binary domestication variable FIRST
  domesticates <- c("goat", "Sheep", "Yak", "Cattle", "Reindeer")
  df$Domesticated <- ifelse(df$Species %in% domesticates, 1, 0)

  # Scale ONLY continuous traits (already log-transformed in CSV, except Chromosome_number)
  continuous_traits <- c("Body_size_g", "Generation_time_years", "Longevity_years",
                         "Chromosome_number", "Heterozygosity", "Group_size_mean",
                         "Body_size_ratio")
  log_prefixed <- c("log_Body_size_g", "log_Generation_time_years", "log_Longevity_years",
                    "Chromosome_number", "log_Heterozygosity", "log_Group_size_mean",
                    "log_Body_size_ratio")
  if (all(log_prefixed %in% colnames(df))) {
    df[continuous_traits] <- df[log_prefixed]
  }
  df[continuous_traits] <- scale(df[continuous_traits])

  # Keep Domesticated as 0/1 (DO NOT SCALE)
  loadings_col <- if ("log_Loadings" %in% colnames(df)) "log_Loadings" else "Loadings"
  df$log_Loadings <- scale(df[[loadings_col]])[, 1]

  shared <- intersect(rownames(df), rownames(V_mat))
  df <- df[shared, , drop = FALSE]
  V_sub <- V_mat[shared, shared]
  list(data = df, V = V_sub)
}

# Rate-level data
dnds_rate <- prepare_rate_data(file.path(DATA_DIR, "dnds_traits_imp.csv"), V)
ig_rate   <- prepare_rate_data(file.path(DATA_DIR, "ig_traits_imp.csv"), V)
dn_rate   <- prepare_rate_data(file.path(DATA_DIR, "dn_traits_imp.csv"), V)
ds_rate   <- prepare_rate_data(file.path(DATA_DIR, "ds_traits_imp.csv"), V)

log_msg("Rate-level data: dN/dS n=", nrow(dnds_rate$data),
        ", IG n=", nrow(ig_rate$data),
        ", dN n=", nrow(dn_rate$data),
        ", dS n=", nrow(ds_rate$data))


# ── Section 4: Model formulas ───────────────────────────────────────────────

formula_rate <- as.formula(
  paste("log_rate ~", paste(trait_cols, collapse = " + "),
        "+ (1 | gr(phylo, cov = V))")
)

formula_pc <- as.formula(
  paste("log_Loadings ~", paste(trait_cols, collapse = " + "),
        "+ (1 | gr(phylo, cov = V))")
)

log_msg("Rate formula: ", deparse(formula_rate))
log_msg("PC formula: ", deparse(formula_pc))


# ── Section 5: Rate-level fitting ────────────────────────────────────────────

log_msg("=== RATE-LEVEL MODEL FITTING ===")

fit_brm <- function(formula, data, V_mat, prior_set, mcmc, label) {
  log_msg("  Fitting: ", label)
  m <- brm(
    formula  = formula,
    data     = data,
    family   = gaussian(),
    data2    = list(V = V_mat),
    prior    = prior_set,
    chains   = mcmc$chains,
    cores    = 1,
    iter     = mcmc$iter,
    warmup   = mcmc$warmup,
    thin     = mcmc$thin,
    control  = mcmc$control,
    init     = mcmc$init,
    seed     = mcmc$seed
  )
  log_msg("  Done: ", label)
  m
}

rate_specs <- list(
  list(name = "dnds_rate_dom", dat = dnds_rate, label = "dN/dS rate (with dom)"),
  list(name = "ig_rate_dom",   dat = ig_rate,   label = "IG rate (with dom)"),
  list(name = "dn_rate_dom",   dat = dn_rate,   label = "dN rate (with dom)"),
  list(name = "ds_rate_dom",   dat = ds_rate,   label = "dS rate (with dom)")
)

rate_models <- list()
for (spec in rate_specs) {
  rds_path <- file.path(BAYES_DIR, paste0(spec$name, "_brmsfit.rds"))
  if (file.exists(rds_path)) {
    log_msg("  Loading existing: ", spec$label)
    rate_models[[spec$name]] <- readRDS(rds_path)
  } else {
    rate_models[[spec$name]] <- fit_brm(
      formula_rate, spec$dat$data, spec$dat$V, priors_main, mcmc_settings, spec$label
    )
    saveRDS(rate_models[[spec$name]], rds_path)
  }
}


# ── Section 6: Extract rate-level results ────────────────────────────────────

extract_results <- function(model, model_name) {
  fe <- as.data.frame(fixef(model))
  fe$Parameter <- rownames(fe)
  fe$model <- model_name

  r2 <- tryCatch(bayes_R2(model), error = function(e) NA)
  if (is.data.frame(r2)) {
    fe$Bayes_R2 <- r2$Estimate[1]
  } else if (is.numeric(r2)) {
    fe$Bayes_R2 <- r2[1]
  } else {
    fe$Bayes_R2 <- NA
  }

  pd <- tryCatch(as.data.frame(p_direction(model)), error = function(e) NULL)
  if (!is.null(pd)) {
    fe <- merge(fe, pd[, c("Parameter", "pd")], by = "Parameter", all.x = TRUE)
  } else {
    fe$pd <- NA
  }
  fe
}

rate_coefs <- bind_rows(lapply(names(rate_models), function(nm) {
  extract_results(rate_models[[nm]], nm)
}))
write.csv(rate_coefs, file.path(BAYES_DIR, "rate_coefficients_dom.csv"), row.names = FALSE)

# Posterior predictive checks
pdf(file.path(BAYES_DIR, "pp_checks_rate_dom.pdf"), width = 10, height = 8)
for (nm in names(rate_models)) {
  print(pp_check(rate_models[[nm]], type = "dens_overlay", ndraws = 100) +
          ggtitle(nm))
}
dev.off()
log_msg("Rate-level fitting complete")


# ── Section 7: PC-level fitting ──────────────────────────────────────────────

log_msg("=== PC-LEVEL MODEL FITTING ===")

# 6 dN/dS PCs (ClockstaRX flagged all 6 as significant) + 4 IG PCs
pc_specs <- c(
  lapply(1:6, function(i) {
    list(
      name    = paste0("dnds_PC", i, "_dom"),
      csv     = file.path(OUTPUT_DIR, "PC", paste0("PC", i, "_imputed_dataset.csv")),
      label   = paste0("dN/dS PC", i, " (with dom)")
    )
  }),
  lapply(1:4, function(i) {
    list(
      name    = paste0("ig_PC", i, "_dom"),
      csv     = file.path(OUTPUT_DIR, "PC", paste0("PC", i, "_imputed_ig.csv")),
      label   = paste0("IG PC", i, " (with dom)")
    )
  })
)

# Per-spec skip: load existing fits from disk, only fit missing ones
existing_mask <- sapply(pc_specs, function(spec) {
  file.exists(file.path(PC_DIR, paste0(spec$name, "_brmsfit.rds")))
})

pc_models <- vector("list", length(pc_specs))
names(pc_models) <- sapply(pc_specs, `[[`, "name")

if (any(existing_mask)) {
  log_msg("Loading ", sum(existing_mask), " existing PC-level models...")
  for (i in which(existing_mask)) {
    pc_models[[i]] <- readRDS(file.path(PC_DIR, paste0(pc_specs[[i]]$name, "_brmsfit.rds")))
  }
}

to_fit <- which(!existing_mask)
if (length(to_fit) > 0) {
  log_msg("Fitting ", length(to_fit), " new PC-level model(s): ",
          paste(sapply(pc_specs[to_fit], `[[`, "name"), collapse = ", "))
  new_fits <- future_map(pc_specs[to_fit], function(spec) {
    pc_dat <- prepare_pc_data(spec$csv, V)
    fit_brm(formula_pc, pc_dat$data, pc_dat$V, priors_pc, mcmc_settings, spec$label)
  }, .options = furrr_options(seed = TRUE))

  for (j in seq_along(to_fit)) {
    i  <- to_fit[j]
    nm <- pc_specs[[i]]$name
    pc_models[[i]] <- new_fits[[j]]
    saveRDS(pc_models[[i]], file.path(PC_DIR, paste0(nm, "_brmsfit.rds")))
    capture.output(summary(pc_models[[i]]),
                   file = file.path(PC_DIR, paste0(nm, "_summary.txt")))
    coef_df <- as.data.frame(fixef(pc_models[[i]]))
    coef_df$Parameter <- rownames(coef_df)
    coef_df$model <- nm
    write.csv(coef_df, file.path(PC_DIR, paste0(nm, "_coefficients.csv")), row.names = FALSE)
  }
}

# Combined PC coefficients with R² and pd
pc_coefs <- bind_rows(lapply(names(pc_models), function(nm) {
  extract_results(pc_models[[nm]], nm)
}))
write.csv(pc_coefs, file.path(PC_DIR, "pc_coefficients_dom.csv"), row.names = FALSE)

# PP checks for PC models
pdf(file.path(PC_DIR, "pp_checks_pc_dom.pdf"), width = 10, height = 8)
for (nm in names(pc_models)) {
  print(pp_check(pc_models[[nm]], type = "dens_overlay", ndraws = 100) +
          ggtitle(nm))
}
dev.off()
log_msg("PC-level fitting complete")


# ── Section 9: Convergence diagnostics ───────────────────────────────────────

log_msg("=== CONVERGENCE DIAGNOSTICS ===")

extract_diagnostics <- function(model, model_name) {
  s <- summary(model)
  all_pars <- rbind(s$fixed, s$random$phylo, s$spec_pars)
  np <- nuts_params(model)
  n_div <- sum(np$Value[np$Parameter == "divergent__"])

  max_td <- tryCatch(
    model$fit@sim$control[[1]]$max_treedepth,
    error = function(e) 15
  )
  n_tree <- sum(np$Value[np$Parameter == "treedepth__"] >= max_td)

  # Per-parameter diagnostics
  par_diag <- data.frame(
    model     = model_name,
    parameter = rownames(all_pars),
    Rhat      = all_pars$Rhat,
    Bulk_ESS  = all_pars$Bulk_ESS,
    Tail_ESS  = all_pars$Tail_ESS,
    row.names = NULL
  )

  # Model-level summary
  model_diag <- data.frame(
    model         = model_name,
    max_Rhat      = max(all_pars$Rhat, na.rm = TRUE),
    min_Bulk_ESS  = min(all_pars$Bulk_ESS, na.rm = TRUE),
    min_Tail_ESS  = min(all_pars$Tail_ESS, na.rm = TRUE),
    n_divergences = n_div,
    n_treedepth   = n_tree,
    converged     = max(all_pars$Rhat, na.rm = TRUE) < 1.02,
    row.names     = NULL
  )

  list(parameters = par_diag, summary = model_diag)
}

all_models <- c(rate_models, pc_models)

diag_results <- lapply(names(all_models), function(nm) {
  tryCatch(extract_diagnostics(all_models[[nm]], nm),
           error = function(e) {
             list(
               parameters = data.frame(model = nm, parameter = NA, Rhat = NA,
                                       Bulk_ESS = NA, Tail_ESS = NA),
               summary = data.frame(model = nm, max_Rhat = NA, min_Bulk_ESS = NA,
                                    min_Tail_ESS = NA, n_divergences = NA,
                                    n_treedepth = NA, converged = FALSE)
             )
           })
})

# Model-level summary
diagnostics <- bind_rows(lapply(diag_results, `[[`, "summary"))
write.csv(diagnostics, file.path(BAYES_DIR, "diagnostics_summary_dom.csv"), row.names = FALSE)

# Per-parameter Rhat table
param_diagnostics <- bind_rows(lapply(diag_results, `[[`, "parameters"))
write.csv(param_diagnostics, file.path(BAYES_DIR, "diagnostics_per_parameter_dom.csv"), row.names = FALSE)

n_converged <- sum(diagnostics$converged, na.rm = TRUE)
n_total     <- nrow(diagnostics)
log_msg("Diagnostics: ", n_converged, "/", n_total, " models converged")

if (any(!diagnostics$converged, na.rm = TRUE)) {
  log_msg("WARNING: Non-converged models:")
  failed <- diagnostics[!diagnostics$converged | is.na(diagnostics$converged), ]
  for (i in seq_len(nrow(failed))) {
    log_msg("  ", failed$model[i], " — Rhat=", round(failed$max_Rhat[i], 3),
            ", Bulk_ESS=", round(failed$min_Bulk_ESS[i]),
            ", div=", failed$n_divergences[i])
  }
}


# ── Section 10: Summary ─────────────────────────────────────────────────────

log_msg("=== SUMMARY ===")
log_msg("Output files:")
log_msg("  ", file.path(BAYES_DIR, "rate_coefficients_dom.csv"))
log_msg("  ", file.path(PC_DIR, "pc_coefficients_dom.csv"))
log_msg("  ", file.path(BAYES_DIR, "diagnostics_summary_dom.csv"))
log_msg("  ", file.path(BAYES_DIR, "diagnostics_per_parameter_dom.csv"))
log_msg("  ", file.path(BAYES_DIR, "pp_checks_rate_dom.pdf"))
log_msg("  ", file.path(PC_DIR, "pp_checks_pc_dom.pdf"))
log_msg("  Note: exponential(1) sigma prior — compare with domestication_bayes/")
log_msg("  Note: These models INCLUDE Domesticated predictor for comparison")

log_msg("--- Key rate-level coefficients ---")
key_params <- c("Body_size_g", "Chromosome_number", "Domesticated")
for (nm in names(rate_models)) {
  cat("\n", nm, ":\n")
  fe <- fixef(rate_models[[nm]])
  available <- intersect(key_params, rownames(fe))
  print(round(fe[available, ], 3))
}

plan(sequential)
log_msg("=== ALL DONE ===")
