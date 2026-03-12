# Test exponential(1) sigma prior on ig_rate — compare ESS vs current student_t(3,0,10)
library(brms)
library(ape)

BASE_DIR <- "ruminants_project"
DATA_DIR <- file.path(BASE_DIR, "data")

# ── Data ─────────────────────────────────────────────────────────────────────

load(file.path(DATA_DIR, "trs.Rdata"))
cl_rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")
V <- ape::vcv.phylo(cl_rumsptimetr, corr = TRUE)

trait_cols <- c("Body_size_g", "Generation_time_years", "Longevity_years",
                "Chromosome_number", "Heterozygosity", "Group_size_mean",
                "Body_size_ratio")

d <- read.csv(file.path(DATA_DIR, "ig_traits_imp.csv"))
rownames(d) <- d$X
d$phylo <- d$X
d[trait_cols] <- scale(d[trait_cols])
d$log_rate <- scale(d$rate)[, 1]
shared <- intersect(rownames(d), rownames(V))
d <- d[shared, , drop = FALSE]
V_sub <- V[shared, shared]

formula_rate <- log_rate ~ Body_size_g + Generation_time_years + Longevity_years +
  Chromosome_number + Heterozygosity + Group_size_mean + Body_size_ratio +
  (1 | gr(phylo, cov = V))

mcmc <- list(iter = 50000, warmup = 25000, thin = 2, chains = 4,
             control = list(adapt_delta = 0.999, max_treedepth = 15),
             init = 0, seed = 123)

# ── Fit: exponential(1) sigma prior ──────────────────────────────────────────

priors_exp <- c(
  prior(double_exponential(0, 0.5), class = "b"),
  prior(double_exponential(0, 0.5), class = "Intercept"),
  prior(student_t(3, 0, 1),         class = "sd", group = "phylo"),
  prior(exponential(1),             class = "sigma")
)

cat("Fitting ig_rate with exponential(1) sigma prior...\n")
fit_exp <- brm(
  formula = formula_rate, data = d, family = gaussian(),
  data2 = list(V = V_sub), prior = priors_exp,
  chains = mcmc$chains, cores = 4,
  iter = mcmc$iter, warmup = mcmc$warmup, thin = mcmc$thin,
  control = mcmc$control, init = mcmc$init, seed = mcmc$seed
)

# ── Results ──────────────────────────────────────────────────────────────────

s_exp <- summary(fit_exp)
all_pars <- rbind(s_exp$fixed, s_exp$random$phylo, s_exp$spec_pars)

cat("\n=== exponential(1) sigma prior ===\n")
cat("sigma ESS:        ", round(s_exp$spec_pars["sigma", "Bulk_ESS"]), "\n")
cat("sigma Rhat:       ", round(s_exp$spec_pars["sigma", "Rhat"], 4), "\n")
cat("sigma estimate:   ", round(s_exp$spec_pars["sigma", "Estimate"], 4), "\n")
cat("max Rhat (all):   ", round(max(all_pars$Rhat, na.rm = TRUE), 4), "\n")
cat("min Bulk ESS:     ", round(min(all_pars$Bulk_ESS, na.rm = TRUE)), "\n")
cat("n divergences:    ", sum(nuts_params(fit_exp)$Value[nuts_params(fit_exp)$Parameter == "divergent__"]), "\n")

cat("\nSlope estimates (for comparison with original):\n")
print(round(fixef(fit_exp), 3))

saveRDS(fit_exp, file.path(BASE_DIR, "outputs/bayes_figs/ig_rate_exp_sigma_brmsfit.rds"))
cat("\nModel saved.\n")
