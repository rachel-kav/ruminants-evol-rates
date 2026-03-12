# Plot Bayesian regression coefficients — full sample, WITH domestication
library(tidyverse)
library(patchwork)

output_dir <- "ruminants_project/outputs/"
bayes_dir  <- file.path(output_dir, "domestication_bayes")
pc_dir     <- file.path(bayes_dir, "PC")

# ── Load rate-level coefficients ─────────────────────────────────────────────

rate_coefs <- read.csv(file.path(bayes_dir, "rate_coefficients_dom.csv"))

# Replace dN and dS with exp1 coefficients
exp1_dir <- file.path(output_dir, "domestication_bayes_exp1")
exp1_rate_coefs <- read.csv(file.path(exp1_dir, "rate_coefficients_dom.csv"))
rate_coefs <- rate_coefs %>%
  filter(!model %in% c("dn_rate_dom", "ds_rate_dom")) %>%
  bind_rows(exp1_rate_coefs %>% filter(model %in% c("dn_rate_dom", "ds_rate_dom")))

# Predictor order: Domesticated at top, then match main model order
predictor_order <- c(
  "Domesticated",
  "Body_size_ratio", "Group_size_mean", "Heterozygosity",
  "Chromosome_number", "Longevity_years", "Generation_time_years", "Body_size_g"
)

rate_coefs <- rate_coefs %>%
  filter(Parameter != "Intercept") %>%
  mutate(
    Parameter = factor(Parameter, levels = predictor_order),
    model = factor(model, levels = c("ig_rate_dom", "dnds_rate_dom", "dn_rate_dom", "ds_rate_dom"))
  )

# ── Load PC-level coefficients ───────────────────────────────────────────────

pc_coefs <- read.csv(file.path(pc_dir, "pc_coefficients_dom.csv"))

# Replace specified PC rows with exp1 coefficients (better convergence)
exp1_pc_dir <- file.path(output_dir, "domestication_bayes_exp1", "PC")
ig_pc1_coefs   <- read.csv(file.path(exp1_pc_dir, "ig_PC1_dom_coefficients.csv"))
ig_pc3_coefs   <- read.csv(file.path(exp1_pc_dir, "ig_PC3_dom_coefficients.csv"))
ig_pc4_coefs   <- read.csv(file.path(exp1_pc_dir, "ig_PC4_dom_exp1_coefficients.csv"))
dnds_pc1_coefs <- read.csv(file.path(exp1_pc_dir, "dnds_PC1_dom_coefficients.csv"))
dnds_pc2_coefs <- read.csv(file.path(exp1_pc_dir, "dnds_PC2_dom_coefficients.csv"))

pc_coefs <- pc_coefs %>%
  filter(!model %in% c("ig_PC1_dom", "ig_PC3_dom", "ig_PC4_dom", "dnds_PC1_dom", "dnds_PC2_dom")) %>%
  bind_rows(ig_pc1_coefs, ig_pc3_coefs, ig_pc4_coefs, dnds_pc1_coefs, dnds_pc2_coefs)

pc_coefs <- pc_coefs %>%
  filter(Parameter != "Intercept") %>%
  mutate(Parameter = factor(Parameter, levels = predictor_order))

# ── Save combined plot coefficients ─────────────────────────────────────────

plot_coefs <- bind_rows(
  rate_coefs %>% filter(Parameter != "Intercept"),
  pc_coefs   %>% filter(Parameter != "Intercept")
)

write.csv(plot_coefs,
          file.path(file.path(output_dir, "domestication_bayes_exp1"), "plot_coefficients_combined.csv"),
          row.names = FALSE)

# Split into dnds and ig
pc_dnds <- pc_coefs %>%
  filter(grepl("^dnds_", model)) %>%
  mutate(
    PC = gsub("_dom$", "", gsub("dnds_", "", model)),
    PC = factor(PC, levels = rev(paste0("PC", 1:4)))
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
                position = position_dodge(width = 0.5)) +
  geom_point(aes(x = Estimate, group = PC), size = 2,
             position = position_dodge(width = 0.5)) +
  scale_color_manual(values = color_palette_4, name = "PC") +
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

pdf(file.path(bayes_dir, "bayes_rates_dom.pdf"), height = 7, width = 4, useDingbats = FALSE)
print(combined)
dev.off()

svg(file.path(bayes_dir, "bayes_rates_dom.svg"), height = 7, width = 5)
print(combined)
dev.off()

cat("Figures saved to", bayes_dir, "\n")
