# Test exponential(1) sigma prior on ig_PC4_dom — compare ESS/Rhat vs student_t(3,0,10)
# Original ig_PC4_dom: Rhat=1.55, Bulk_ESS=7, 12444 divergences (sigma collapse to ~0)
library(brms)
library(ape)
BASE_DIR <- "ruminants_project"
DATA_DIR <- file.path(BASE_DIR, "data")
PC_DIR   <- file.path(BASE_DIR, "outputs", "PC")
OUT_DIR  <- file.path(BASE_DIR, "outputs", "domestication_bayes_exp1", "PC")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Phylogeny ─────────────────────────────────────────────────────────────────

load(file.path(DATA_DIR, "trs.Rdata"))
cl_rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")
V <- ape::vcv.phylo(cl_rumsptimetr, corr = TRUE)

# ── Data ──────────────────────────────────────────────────────────────────────

df <- read.csv(file.path(PC_DIR, "PC4_imputed_ig.csv"))
rownames(df) <- df$Species
df$phylo <- df$Species

domesticates <- c("goat", "Sheep", "Yak", "Cattle", "Reindeer")
df$Domesticated <- ifelse(df$Species %in% domesticates, 1, 0)
cat("Domesticated species:", sum(df$Domesticated), "/", nrow(df), "\n")

continuous_traits <- c("Body_size_g", "Generation_time_years", "Longevity_years",
                       "Chromosome_number", "Heterozygosity", "Group_size_mean",
                       "Body_size_ratio")
df[continuous_traits] <- scale(df[continuous_traits])
df$log_Loadings <- scale(df$Loadings)[, 1]

shared <- intersect(rownames(df), rownames(V))
df    <- df[shared, , drop = FALSE]
V_sub <- V[shared, shared]

# ── Formula ───────────────────────────────────────────────────────────────────

formula_pc <- log_Loadings ~ Body_size_g + Generation_time_years + Longevity_years +
  Chromosome_number + Heterozygosity + Group_size_mean + Body_size_ratio +
  Domesticated + (1 | gr(phylo, cov = V))

mcmc <- list(iter = 50000, warmup = 25000, thin = 2, chains = 4,
             control = list(adapt_delta = 0.999, max_treedepth = 15),
             init = 0, seed = 123)

# ── Fit: exponential(1) sigma prior ───────────────────────────────────────────

priors_exp <- c(
  prior(double_exponential(0, 1), class = "b"),
  prior(double_exponential(0, 1), class = "Intercept"),
  prior(student_t(3, 0, 1),       class = "sd", group = "phylo"),
  prior(exponential(1),           class = "sigma")
)

cat("Fitting ig_PC4_dom with exponential(1) sigma prior...\n")
fit_exp <- brm(
  formula = formula_pc, data = df, family = gaussian(),
  data2   = list(V = V_sub), prior = priors_exp,
  chains  = mcmc$chains, cores = 4,
  iter    = mcmc$iter, warmup = mcmc$warmup, thin = mcmc$thin,
  control = mcmc$control, init = mcmc$init, seed = mcmc$seed
)

# ── Results ───────────────────────────────────────────────────────────────────

s   <- summary(fit_exp)
all_pars <- rbind(s$fixed, s$random$phylo, s$spec_pars)
np  <- nuts_params(fit_exp)
n_div <- sum(np$Value[np$Parameter == "divergent__"])

cat("\n=== ig_PC4_dom: exponential(1) sigma prior ===\n")
cat("sigma ESS (bulk):  ", round(s$spec_pars["sigma", "Bulk_ESS"]), "\n")
cat("sigma Rhat:        ", round(s$spec_pars["sigma", "Rhat"], 4), "\n")
cat("sigma estimate:    ", round(s$spec_pars["sigma", "Estimate"], 4),
    " [", round(s$spec_pars["sigma", "l-95% CI"], 4),
    ",",  round(s$spec_pars["sigma", "u-95% CI"], 4), "]\n")
cat("sd_phylo Rhat:     ", round(s$random$phylo["sd(Intercept)", "Rhat"], 4), "\n")
cat("max Rhat (all):    ", round(max(all_pars$Rhat, na.rm = TRUE), 4), "\n")
cat("min Bulk ESS:      ", round(min(all_pars$Bulk_ESS, na.rm = TRUE)), "\n")
cat("min Tail ESS:      ", round(min(all_pars$Tail_ESS, na.rm = TRUE)), "\n")
cat("n divergences:     ", n_div, "\n")

cat("\nCoefficients:\n")
print(round(fixef(fit_exp), 3))

saveRDS(fit_exp, file.path(OUT_DIR, "ig_PC4_dom_exp1_brmsfit.rds"))
cat("\nModel saved to", file.path(OUT_DIR, "ig_PC4_dom_exp1_brmsfit.rds"), "\n")

# ── Write coefficients CSV (same format as pc_coefficients_dom.csv) ───────────

coef_df <- as.data.frame(fixef(fit_exp))
coef_df$Parameter <- rownames(coef_df)
coef_df$model     <- "ig_PC4_dom"
coef_df$Bayes_R2  <- tryCatch(bayes_R2(fit_exp)$Estimate[1], error = function(e) NA)
coef_df$pd        <- NA

coef_csv <- file.path(OUT_DIR, "ig_PC4_dom_exp1_coefficients.csv")
write.csv(coef_df, coef_csv, row.names = FALSE)
cat("Coefficients saved to", coef_csv, "\n")
