# Plot Bayesian regression coefficients — full sample, WITH domestication
# Loads brmsfit .rds objects to extract complete diagnostics (pd, Rhat, ESS, R²)
library(tidyverse)
library(patchwork)
library(brms)
library(bayestestR)

output_dir <- "ruminants_project/outputs/"
bayes_dir  <- file.path(output_dir, "domestication_bayes")
exp1_dir   <- file.path(output_dir, "domestication_bayes_exp1")

# ── Helper: extract complete coefficients from brmsfit ───────────────────────

extract_full_results <- function(fit, model_name) {
  fe <- as.data.frame(fixef(fit))
  fe$Parameter <- rownames(fe)
  fe$model <- model_name

  s <- summary(fit)$fixed
  fe$Rhat     <- s[fe$Parameter, "Rhat"]
  fe$Bulk_ESS <- s[fe$Parameter, "Bulk_ESS"]
  fe$Tail_ESS <- s[fe$Parameter, "Tail_ESS"]

  r2 <- tryCatch(bayes_R2(fit), error = function(e) NA)
  if (is.data.frame(r2)) {
    fe$Bayes_R2 <- r2$Estimate[1]
  } else if (is.numeric(r2)) {
    fe$Bayes_R2 <- r2[1]
  } else {
    fe$Bayes_R2 <- NA
  }

  pd <- tryCatch(as.data.frame(p_direction(fit)), error = function(e) NULL)
  if (!is.null(pd)) {
    fe <- merge(fe, pd[, c("Parameter", "pd")], by = "Parameter", all.x = TRUE)
  } else {
    fe$pd <- NA
  }

  fe
}

# ── Load brmsfit .rds and extract coefficients ───────────────────────────────

# Rate-level: dnds/ig from main dir, dn/ds from exp1 dir
rate_rds <- list(
  dnds_rate_dom = file.path(bayes_dir, "dnds_rate_dom_brmsfit.rds"),
  ig_rate_dom   = file.path(bayes_dir, "ig_rate_dom_brmsfit.rds"),
  dn_rate_dom   = file.path(exp1_dir, "dn_rate_dom_brmsfit.rds"),
  ds_rate_dom   = file.path(exp1_dir, "ds_rate_dom_brmsfit.rds")
)

cat("Extracting rate-level coefficients from .rds files...\n")
rate_coefs <- bind_rows(lapply(names(rate_rds), function(nm) {
  cat("  Loading", nm, "...\n")
  fit <- readRDS(rate_rds[[nm]])
  extract_full_results(fit, nm)
}))

write.csv(rate_coefs, file.path(exp1_dir, "rate_coefficients_dom.csv"), row.names = FALSE)

# PC-level. exp1 is used for dnds_PC1, PC2, PC4, PC5, PC6 and ig_PC1, PC3, PC4;
# student_t(3,0,10) is retained for dnds_PC3 and ig_PC2, where both priors meet
# the diagnostic criteria. See outputs/table_s4_diagnostics_both_priors.csv.
pc_rds <- list(
  dnds_PC1_dom = file.path(exp1_dir, "PC", "dnds_PC1_dom_brmsfit.rds"),
  dnds_PC2_dom = file.path(exp1_dir, "PC", "dnds_PC2_dom_brmsfit.rds"),
  dnds_PC3_dom = file.path(bayes_dir, "PC", "dnds_PC3_dom_brmsfit.rds"),
  # dnds_PC4: exp1. The student_t(3,0,10) fit fails diagnostics (coefficient
  # tail ESS = 202 < 400); exp1 gives tail ESS = 18,093. Estimates agree to 2 dp.
  dnds_PC4_dom = file.path(exp1_dir, "PC", "dnds_PC4_dom_brmsfit.rds"),
  dnds_PC5_dom = file.path(exp1_dir, "PC", "dnds_PC5_dom_brmsfit.rds"),
  dnds_PC6_dom = file.path(exp1_dir, "PC", "dnds_PC6_dom_brmsfit.rds"),
  ig_PC1_dom   = file.path(exp1_dir, "PC", "ig_PC1_dom_brmsfit.rds"),
  ig_PC2_dom   = file.path(bayes_dir, "PC", "ig_PC2_dom_brmsfit.rds"),
  ig_PC3_dom   = file.path(exp1_dir, "PC", "ig_PC3_dom_brmsfit.rds"),
  ig_PC4_dom   = file.path(exp1_dir, "PC", "ig_PC4_dom_exp1_brmsfit.rds")
)

cat("Extracting PC-level coefficients from .rds files...\n")
pc_coefs <- bind_rows(lapply(names(pc_rds), function(nm) {
  cat("  Loading", nm, "...\n")
  fit <- readRDS(pc_rds[[nm]])
  extract_full_results(fit, nm)
}))

write.csv(pc_coefs, file.path(exp1_dir, "pc_coefficients_dom.csv"), row.names = FALSE)

# Predictor order: Domesticated at top, then match main model order
predictor_order <- c(
  "Domesticated",
  "Body_size_ratio", "Group_size_mean", "Heterozygosity",
  "Chromosome_number", "Longevity_years", "Generation_time_years", "Body_size_g"
)

# ── Save combined plot coefficients ─────────────────────────────────────────

plot_coefs <- bind_rows(
  rate_coefs %>% filter(Parameter != "Intercept"),
  pc_coefs   %>% filter(Parameter != "Intercept")
)

write.csv(plot_coefs, file.path(exp1_dir, "plot_coefficients_combined.csv"), row.names = FALSE)

# ── Diagnostics summary (from correct source per model) ──────────────────────

# Use main-run diagnostics for models taken from domestication_bayes/,
# exp1 diagnostics for models taken from domestication_bayes_exp1/
main_diag <- read.csv(file.path(bayes_dir, "diagnostics_summary_dom.csv"))
exp1_diag <- read.csv(file.path(exp1_dir, "diagnostics_summary_dom.csv"))

main_models <- c("dnds_rate_dom", "ig_rate_dom", "ig_PC2_dom", "dnds_PC3_dom", "dnds_PC4_dom")
exp1_models <- c("dn_rate_dom", "ds_rate_dom", "ig_PC1_dom", "ig_PC3_dom", "ig_PC4_dom",
                 "dnds_PC1_dom", "dnds_PC2_dom", "dnds_PC5_dom", "dnds_PC6_dom")

diag_summary <- bind_rows(
  main_diag %>% filter(model %in% main_models),
  exp1_diag %>% filter(model %in% exp1_models)
)
write.csv(diag_summary, file.path(exp1_dir, "diagnostics_combined_dom.csv"), row.names = FALSE)

cat("Complete coefficient CSVs saved to", exp1_dir, "\n")

# ── Prepare for plotting ─────────────────────────────────────────────────────

rate_coefs <- rate_coefs %>%
  filter(Parameter != "Intercept") %>%
  mutate(
    Parameter = factor(Parameter, levels = predictor_order),
    model = factor(model, levels = c("ig_rate_dom", "dnds_rate_dom", "dn_rate_dom", "ds_rate_dom"))
  )

pc_coefs <- pc_coefs %>%
  filter(Parameter != "Intercept") %>%
  mutate(Parameter = factor(Parameter, levels = predictor_order))

# Split into dnds and ig
pc_dnds <- pc_coefs %>%
  filter(grepl("^dnds_", model)) %>%
  mutate(
    PC = gsub("_dom$", "", gsub("dnds_", "", model)),
    PC = factor(PC, levels = rev(paste0("PC", 1:6)))
  )

pc_ig <- pc_coefs %>%
  filter(grepl("^ig_", model)) %>%
  mutate(
    PC = gsub("_dom$", "", gsub("ig_", "", model)),
    PC = factor(PC, levels = rev(paste0("PC", 1:4)))
  )

# ── Colour palettes ─────────────────────────────────────────────────────────

color_palette_4 <- c(
  "PC1" = "#E69F00",  # amber
  "PC2" = "#56B4E9",  # sky blue
  "PC3" = "#D55E00",  # vermillion
  "PC4" = "#CC79A7"   # mauve
)

color_palette_6 <- c(
  color_palette_4,
  "PC5" = "#009E73",  # bluish green
  "PC6" = "#000000"   # black
)

color_palette_rate <- c(
  ig_rate_dom   = "#440154FF",
  dnds_rate_dom = "#7AD151FF",
  dn_rate_dom   = "#F0E442",
  ds_rate_dom   = "#0072B2"
)

# ── Rate-level plot ──────────────────────────────────────────────────────────

rate_plot <- ggplot(rate_coefs, aes(y = Parameter, color = model)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", linewidth = 1) +
  geom_errorbar(aes(xmin = Q2.5, xmax = Q97.5, group = model),
                width = 0, linewidth = 0.8,
                position = position_dodge(width = 0.5)) +
  geom_point(aes(x = Estimate, group = model), size = 2,
             position = position_dodge(width = 0.5)) +
  scale_color_manual(values = color_palette_rate,
                     labels = c("ig_rate_dom" = "IG", "dnds_rate_dom" = "dN/dS",
                                "dn_rate_dom" = "dN", "ds_rate_dom" = "dS"),
                     name = NULL) +
  scale_x_continuous(position = "top", limits = c(-1, 2)) +
  labs(y = NULL, x = "Estimate (95% CI)") +
  theme_minimal() +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.x = element_text(size = 10),
    legend.position = "top"
  )

# ── PC-level IG plot ─────────────────────────────────────────────────────────

ig_plot <- ggplot(pc_ig, aes(y = Parameter, color = PC)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", linewidth = 1) +
  geom_errorbar(aes(xmin = Q2.5, xmax = Q97.5, group = PC),
                width = 0, linewidth = 0.8,
                position = position_dodge(width = 0.5)) +
  geom_point(aes(x = Estimate, group = PC), size = 2,
             position = position_dodge(width = 0.5)) +
  scale_color_manual(values = color_palette_4, name = "PC") +
  scale_x_continuous(position = "top") +
  labs(y = NULL, x = "IG PCs") +
  theme_minimal() +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.x = element_text(size = 10),
    legend.position = "top"
  )

# ── PC-level dN/dS plot ─────────────────────────────────────────────────────

dnds_plot <- ggplot(pc_dnds, aes(y = Parameter, color = PC)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", linewidth = 1) +
  geom_errorbar(aes(xmin = Q2.5, xmax = Q97.5, group = PC),
                width = 0, linewidth = 0.8,
                position = position_dodge(width = 0.75)) +
  geom_point(aes(x = Estimate, group = PC), size = 2,
             position = position_dodge(width = 0.75)) +
  scale_color_manual(values = color_palette_6, name = "PC") +
  scale_x_continuous(position = "top") +
  labs(y = NULL, x = "dN/dS PCs") +
  theme_minimal() +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.x = element_text(size = 10),
    legend.position = "top"
  )

# ── Combined plot ────────────────────────────────────────────────────────────

combined <- (rate_plot + ig_plot + dnds_plot) +
  patchwork::plot_layout(ncol = 3, widths = c(1, 1, 1))

pdf(file.path(bayes_dir, "bayes_rates_dom.pdf"), height = 7.35, width = 4, useDingbats = FALSE)
print(combined)
dev.off()

svg(file.path(bayes_dir, "bayes_rates_dom.svg"), height = 7.35, width = 4.75)
print(combined)
dev.off()

cat("Figures saved to", bayes_dir, "\n")
