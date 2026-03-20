#explorating clockstarx results and raw rates distributions
setwd("/Users/qjs599/Desktop/ruminants")
library(ape)
library(ggplot2)
library(tidyverse)

load("ruminants_project/data/clockstarx_results/dndsclock_6.10.RData")
load("ruminants_project/data/trs.Rdata")
#dndstrs <- lapply(dndstrs, function(tree) {
 #   drop.tip(tree, "KillerWhal")  })
#rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")
data <- crxdnds
phylo_tree <- crxdnds$median.clock.tree

rates_matrix <- data@.Data[[1]]
  
  # Access the imputed clocks rates matrix
imputed_clocks <- data$imputed.clocks
  
  # Get phylo tree and identify tip branches
num_tips <- length(phylo_tree$tip.label)
edges <- phylo_tree$edge
tip_edges <- edges[edges[, 2] <= num_tips, ]
tip_branch_indices <- which(edges[, 2] <= num_tips)
raw_rates <- crxdnds$raw.rates.matrix
tip_rates <- raw_rates[tip_branch_indices, , drop = FALSE]
  
  # Ensure orientation: want rows = species (tips), cols = loci/draws
  n_tips <- length(phylo_tree$tip.label)
  if (nrow(tip_rates) == n_tips) {
    rownames(tip_rates) <- phylo_tree$tip.label
  } else if (ncol(tip_rates) == n_tips) {
    tip_rates <- t(tip_rates)
    rownames(tip_rates) <- phylo_tree$tip.label
  } else {
    warning("Could not confidently orient 'tip_rates' to have species as rows; proceeding with available rownames/colnames.")
  }

# Build long dataframe using species (rownames) as labels
tip_rates_df <- as.data.frame(tip_rates) %>%
  tibble::rownames_to_column(var = "Species") %>%
  pivot_longer(
    cols = -Species,
    names_to = "Source",
    values_to = "Rate"
  ) %>%
  filter(!is.na(Rate))

ggplot(tip_rates_df, aes(x = Species, y = Rate)) +
  geom_violin(fill = "steelblue", alpha = 0.7) +
  labs(x = "Species (terminal branches)", y = "Raw relative rate") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))


# Build long dataframe of terminal-tip rates labelled by species
# Expectation: `tip_rates` rows = terminal tips (species), cols = loci or draws
if (is.matrix(tip_rates) || (is.array(tip_rates) && length(dim(tip_rates))==2)) {
  # ensure rownames are species
  if (is.null(rownames(tip_rates))) rownames(tip_rates) <- paste0("tip", seq_len(nrow(tip_rates)))

  df_long <- as.data.frame(tip_rates) %>%
    tibble::rownames_to_column(var = "Species") %>%
    pivot_longer(cols = -Species, names_to = "Source", values_to = "Rate") %>%
    filter(!is.na(Rate))

  # order species by median rate for plotting
  species_order <- df_long %>% group_by(Species) %>% summarize(med = median(Rate, na.rm = TRUE)) %>% arrange(med) %>% pull(Species)
  df_long$Species <- factor(df_long$Species, levels = species_order)

  # sensible y-limits (1st-99th percentiles) to avoid extreme tails
  ylims <- quantile(df_long$Rate, probs = c(0.01, 0.99), na.rm = TRUE)

  p <- ggplot(df_long, aes(x = Species, y = Rate)) +
    geom_violin(fill = "gray90", color = NA, scale = "width", trim = FALSE) +
    stat_summary(fun = median, geom = "point", size = 1.5, color = "red") +
    geom_jitter(height = 0, width = 0.05, alpha = 0.2, size = 0.6) +
    coord_flip() +
    scale_y_continuous(limits = c(ylims[1], ylims[2])) +
    theme_minimal() +
    xlab("Species (terminal tips)") + ylab("Raw relative rate")

  # show and save
  print(p)
  ggsave("ruminants_project/outputs/fig/tip_rates_violins.png", plot = p, width = 8, height = max(6, length(species_order)*0.2), dpi = 300)
} else {
  stop("`tip_rates` must be a matrix or 2D array with terminal tips as rows")
}

