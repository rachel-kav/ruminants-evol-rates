# Violin plots of per-species rate distributions — dN/dS and IG
# Highlights domesticated species
library(ape)
library(tidyverse)

setwd("/Users/qjs599/Desktop/ruminants")

# ── Load data ────────────────────────────────────────────────────────────────

load("ruminants_project/data/clockstarx_results/dndsclock_6.10.RData")
load("ruminants_project/data/clockstarx_results/crxig_25.11.RData")
load("ruminants_project/data/trs.Rdata")

output_dir <- "ruminants_project/outputs/fig"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Drop outgroup
cl_rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")

domesticates <- c("goat", "Sheep", "Yak", "Cattle", "Reindeer")

# ── Helper: extract per-species rate distributions ───────────────────────────

extract_tip_rates <- function(crx_obj, phylo_tree) {
  raw_rates <- crx_obj$raw.rates.matrix
  num_tips <- length(phylo_tree$tip.label)
  edges <- phylo_tree$edge
  tip_branch_indices <- which(edges[, 2] <= num_tips)

  # raw.rates.matrix: rows = branches, cols = loci
  tip_rates <- raw_rates[tip_branch_indices, , drop = FALSE]
  rownames(tip_rates) <- phylo_tree$tip.label

  # Pivot to long format: one row per locus × species
  tip_long <- as.data.frame(tip_rates) %>%
    rownames_to_column("Species") %>%
    pivot_longer(-Species, names_to = "Locus", values_to = "Rate") %>%
    filter(!is.na(Rate)) %>%
    select(-Locus)

  tip_long
}

# ── Extract rates ────────────────────────────────────────────────────────────

dnds_long <- extract_tip_rates(crxdnds, cl_rumsptimetr) %>%
  mutate(Type = "dN/dS")

ig_long <- extract_tip_rates(crxig, cl_rumsptimetr) %>%
  mutate(Type = "IG")

# ── Order species by median rate (dN/dS) and flag domesticates ───────────────

species_order <- dnds_long %>%
  group_by(Species) %>%
  summarise(med = median(Rate, na.rm = TRUE)) %>%
  arrange(med) %>%
  pull(Species)

dnds_long <- dnds_long %>%
  mutate(
    Species = factor(Species, levels = species_order),
    Domesticated = ifelse(Species %in% domesticates, "Domesticated", "Wild")
  )

ig_long <- ig_long %>%
  mutate(
    Species = factor(Species, levels = species_order),
    Domesticated = ifelse(Species %in% domesticates, "Domesticated", "Wild")
  )

# ── Colour palette ───────────────────────────────────────────────────────────

dom_cols <- c("Domesticated" = "#D55E00", "Wild" = "grey70")

# ── dN/dS violin plot ────────────────────────────────────────────────────────

dnds_ylim <- quantile(dnds_long$Rate, probs = c(0.01, 0.99), na.rm = TRUE)

p_dnds <- ggplot(dnds_long, aes(x = Species, y = Rate, fill = Domesticated)) +
  geom_violin(scale = "width", linewidth = 0.3, colour = "grey30", trim = FALSE) +
  stat_summary(fun = median, geom = "point", size = 0.8, colour = "black") +
  scale_fill_manual(values = dom_cols, name = NULL) +
  coord_flip(ylim = dnds_ylim) +
  labs(y = "dN/dS rate (per gene)", x = NULL,
       title = "dN/dS rate distributions across ruminant species") +
  theme_minimal() +
  theme(
    legend.position = "top",
    axis.text.y = element_text(size = 7),
    panel.grid.major.y = element_blank()
  )

# ── IG violin plot ───────────────────────────────────────────────────────────

p_ig <- ggplot(ig_long, aes(x = Species, y = Rate, fill = Domesticated)) +
  geom_violin(scale = "width", linewidth = 0.3, colour = "grey30") +
  stat_summary(fun = median, geom = "point", size = 0.8, colour = "black") +
  scale_fill_manual(values = dom_cols, name = NULL) +
  coord_flip() +
  labs(y = "IG rate (per locus)", x = NULL,
       title = "Intergenic rate distributions across ruminant species") +
  theme_minimal() +
  theme(
    legend.position = "top",
    axis.text.y = element_text(size = 7),
    panel.grid.major.y = element_blank()
  )

# ── Save ─────────────────────────────────────────────────────────────────────

ggsave(file.path(output_dir, "violin_dnds_rates.pdf"),
       plot = p_dnds, width = 8, height = 10)
ggsave(file.path(output_dir, "violin_dnds_rates.svg"),
       plot = p_dnds, width = 8, height = 10)

ggsave(file.path(output_dir, "violin_ig_rates.pdf"),
       plot = p_ig, width = 8, height = 10)
ggsave(file.path(output_dir, "violin_ig_rates.svg"),
       plot = p_ig, width = 8, height = 10)

cat("Violin plots saved to", output_dir, "\n")
