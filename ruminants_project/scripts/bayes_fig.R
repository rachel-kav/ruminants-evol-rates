# Plot Bayesian regression coefficients — full sample, no domestication
library(tidyverse)
library(patchwork)

output_dir <- "ruminants_project/outputs/"
bayes_dir  <- file.path(output_dir, "bayes_figs")
pc_dir     <- file.path(output_dir, "PC")

# ── Load rate-level coefficients ─────────────────────────────────────────────

rate_coefs <- read.csv(file.path(bayes_dir, "rate_coefficients.csv"))
rate_coefs <- rate_coefs %>%
  filter(Parameter != "Intercept") %>%
  mutate(
    Parameter = factor(Parameter, levels = rev(unique(Parameter))),
    model = factor(model, levels = c("ig_rate", "dnds_rate"))
  )

# ── Load PC-level coefficients ───────────────────────────────────────────────

pc_coefs <- read.csv(file.path(pc_dir, "pc_coefficients.csv"))
pc_coefs <- pc_coefs %>%
  filter(Parameter != "Intercept")

# Split into dnds and ig
pc_dnds <- pc_coefs %>%
  filter(grepl("^dnds_", model)) %>%
  mutate(
    PC = gsub("dnds_", "", model),
    Parameter = factor(Parameter, levels = rev(unique(Parameter))),
    PC = factor(PC, levels = rev(paste0("PC", 1:4)))
  )

pc_ig <- pc_coefs %>%
  filter(grepl("^ig_", model)) %>%
  mutate(
    PC = gsub("ig_", "", model),
    Parameter = factor(Parameter, levels = rev(unique(Parameter))),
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
  ig_rate   = "#440154FF",
  dnds_rate = "#7AD151FF"
)

# ── Rate-level plot ──────────────────────────────────────────────────────────

rate_plot <- ggplot(rate_coefs, aes(y = Parameter, color = model)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", linewidth = 1) +
  geom_errorbar(aes(xmin = Q2.5, xmax = Q97.5, group = model),
                width = 0, linewidth = 1.2,
                position = position_dodge(width = 0.6)) +
  geom_point(aes(x = Estimate, group = model), size = 3,
             position = position_dodge(width = 0.6)) +
  scale_color_manual(values = color_palette_rate,
                     labels = c("ig_rate" = "IG", "dnds_rate" = "dN/dS"),
                     name = NULL) +
  scale_x_continuous(position = "top", limits = c(-1, 1), expand = c(0, 0)) +
  labs(y = "Predictor", x = "Estimate (95% CI)") +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 10),
    legend.position = "top"
  )

# ── PC-level IG plot ─────────────────────────────────────────────────────────

ig_plot <- ggplot(pc_ig, aes(y = Parameter, color = PC)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", linewidth = 1) +
  geom_errorbar(aes(xmin = Q2.5, xmax = Q97.5, group = PC),
                width = 0, linewidth = 1.2,
                position = position_dodge(width = 0.6)) +
  geom_point(aes(x = Estimate, group = PC), size = 3,
             position = position_dodge(width = 0.6)) +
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
                width = 0, linewidth = 1.2,
                position = position_dodge(width = 0.6)) +
  geom_point(aes(x = Estimate, group = PC), size = 3,
             position = position_dodge(width = 0.6)) +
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
  patchwork::plot_layout(ncol = 3)

pdf(file.path(bayes_dir, "bayes_rates.pdf"), height = 10, width = 6, useDingbats = FALSE)
print(combined)
dev.off()

svg(file.path(bayes_dir, "bayes_rates.svg"), height = 10, width = 6)
print(combined)
dev.off()

cat("Figures saved to", bayes_dir, "\n")
