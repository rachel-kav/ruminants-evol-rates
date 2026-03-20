# Standalone dotplot script — source this directly
library(tidyverse)

output_dir <- "ruminants_project/outputs"
pcs <- paste0("PC", 1:6)

enrich_results <- readRDS(file.path(output_dir, "enrich", "enrich_results_20pct.rds"))

# Extract significant results from top and bottom 20% across all PCs
dot_rows <- list()

for (pc in pcs) {
  res <- enrich_results[[pc]]

  for (direction in c("top", "bot")) {
    enrich_obj <- res[[direction]]
    sig <- enrich_obj@result[enrich_obj@result$p.adjust < 0.01, ]

    if (nrow(sig) > 0) {
      sig$PC <- pc
      sig$Direction <- ifelse(direction == "top", "Top 20%", "Bottom 20%")
      dot_rows[[length(dot_rows) + 1]] <- sig
    }
  }
}

cat("Found", length(dot_rows), "PC-direction combos with significant pathways\n")

dot_df <- bind_rows(dot_rows)

dot_df <- dot_df %>%
  mutate(
    GeneRatio_num = sapply(GeneRatio, function(x) {
      parts <- as.numeric(strsplit(x, "/")[[1]])
      parts[1] / parts[2]
    })
  )

dot_top <- dot_df %>% filter(Direction == "Top 20%") %>%
  arrange(desc(GeneRatio_num)) %>% head(15)
dot_bot <- dot_df %>% filter(Direction == "Bottom 20%") %>%
  arrange(desc(GeneRatio_num)) %>% head(15)

dot_both <- bind_rows(dot_top, dot_bot) %>%
  arrange(desc(GeneRatio_num)) %>%
  mutate(Description = factor(Description, levels = rev(unique(Description))))

cat("Plotting", nrow(dot_both), "pathways\n")

p <- ggplot(dot_both, aes(x = GeneRatio_num, y = Description)) +
  geom_point(aes(size = Count, colour = p.adjust, shape = Direction), stroke = 1.5) +
  scale_colour_viridis_c(direction = -1, name = "Adjusted\np-value",
                         option = "viridis",
                         labels = function(x) {
                           exp <- floor(log10(x))
                           coef <- x / 10^exp
                           parse(text = paste0(round(coef, 1), " %*% 10^", exp))
                         }) +
  scale_shape_manual(values = c("Top 20%" = 6, "Bottom 20%" = 17),
                     name = "Direction",
                     guide = guide_legend(override.aes = list(size = 5))) +
  scale_size_continuous(name = "Gene count", range = c(3, 10),
                       guide = guide_legend(override.aes = list(shape = 17))) +
  labs(x = "Gene ratio", y = NULL) +
  theme_minimal() +
  guides(colour = guide_colourbar(barwidth = unit(0.4, "cm"))) +
  theme(text = element_text(colour = "black"),
        axis.text.y = element_text(size = 14, colour = "black"),
        axis.text.x = element_text(size = 14, colour = "black"),
        axis.title.x = element_text(size = 16, colour = "black"),
        legend.text = element_text(size = 14, colour = "black"),
        legend.title = element_text(size = 15, colour = "black"),
        legend.position = "right",
        plot.margin = margin(t = 15, r = 5, b = 5, l = 5)) +
  coord_cartesian(clip = "off")

ggsave(file.path(output_dir, "fig", "dotplot_dnds.svg"),
       plot = p, width = 10, height = 10)
ggsave(file.path(output_dir, "fig", "dotplot_dnds.pdf"),
       plot = p, width = 10, height = 10)

cat("Saved to", file.path(output_dir, "enrich", "dotplot_dnds.svg"), "\n")
