# Two-panel figure: PC1 loadings bar + raw rate heatmap for Fanconi anemia genes
library(ape)
library(tidyverse)
library(biomaRt)
library(ComplexHeatmap)
library(circlize)

setwd("/Users/qjs599/Desktop/ruminants")

output_dir <- "ruminants_project/outputs/fig"

# ── Load data ────────────────────────────────────────────────────────────────

load("ruminants_project/data/clockstarx_results/dndsclock_6.10.RData")
load("ruminants_project/data/trs.Rdata")

cl_rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")
cl_dndstrs     <- lapply(dndstrs, function(tree) drop.tip(tree, "KillerWhal"))
domesticates   <- c("goat", "Sheep", "Yak", "Cattle", "Reindeer")

# Gene names (transcript IDs) — same as gene_enrich.qmd
gene_names <- names(cl_dndstrs)
cat("Total transcripts in analysis:", length(gene_names), "\n")

# ── Get Fanconi ENTREZ IDs from enrichment result ────────────────────────────

enrich_results <- readRDS("ruminants_project/outputs/enrich/enrich_results_20pct.rds")
fanconi_entrez <- enrich_results[["PC1"]]$top@result %>%
  filter(ID == "bta03460") %>%
  pull(geneID) %>%
  strsplit("/") %>%
  .[[1]]

cat("Fanconi ENTREZ IDs:", length(fanconi_entrez), "\n")

# ── BioMart: map transcript IDs → gene info ───────────────────────────────────

cat("Fetching BioMart mappings...\n")
mart <- useEnsembl("ensembl", dataset = "btaurus_gene_ensembl")

# Map our transcript IDs to entrez + gene names
gene_mappings <- getBM(
  attributes = c("ensembl_transcript_id", "ensembl_gene_id",
                 "entrezgene_id", "external_gene_name"),
  filters    = "ensembl_transcript_id",
  values     = gene_names,
  mart       = mart
)

cat("Mapped", nrow(gene_mappings), "transcripts\n")

# Filter to Fanconi genes via ENTREZ ID
fanconi_map <- gene_mappings %>%
  filter(entrezgene_id %in% fanconi_entrez) %>%
  filter(!is.na(ensembl_transcript_id), !is.na(external_gene_name)) %>%
  distinct(ensembl_transcript_id, entrezgene_id, external_gene_name)

cat("Fanconi transcripts found:", nrow(fanconi_map), "\n")
cat("Genes:", paste(unique(fanconi_map$external_gene_name), collapse = ", "), "\n")

# ── Extract PC1 loadings ──────────────────────────────────────────────────────

pca_data <- crxdnds@.Data[[8]]
pc1_vals <- pca_data$empPCA$x[, "PC1"]
names(pc1_vals) <- gene_names

fanconi_loadings <- pc1_vals[fanconi_map$ensembl_transcript_id]
names(fanconi_loadings) <- fanconi_map$external_gene_name[
  match(names(fanconi_loadings), fanconi_map$ensembl_transcript_id)
]

# One transcript per gene — highest absolute loading
loading_df <- data.frame(
  Gene    = names(fanconi_loadings),
  Loading = fanconi_loadings
) %>%
  group_by(Gene) %>%
  slice_max(abs(Loading), n = 1) %>%
  ungroup() %>%
  arrange(desc(Loading))

cat("Genes with loadings:", nrow(loading_df), "\n")

# ── Extract raw rates ─────────────────────────────────────────────────────────

raw_rates <- crxdnds$raw.rates.matrix
num_tips       <- length(cl_rumsptimetr$tip.label)
edges          <- cl_rumsptimetr$edge
tip_branch_idx <- which(edges[, 2] <= num_tips)

tip_rates <- raw_rates[tip_branch_idx, , drop = FALSE]
rownames(tip_rates) <- cl_rumsptimetr$tip.label

# Match columns by transcript ID
fanconi_transcripts <- fanconi_map %>%
  inner_join(loading_df, by = "Gene") %>%
  group_by(Gene) %>%
  slice_max(abs(Loading), n = 1) %>%
  ungroup()

# Only keep transcripts that exist as columns in tip_rates
available <- fanconi_transcripts$ensembl_transcript_id %in% colnames(tip_rates)
fanconi_transcripts <- fanconi_transcripts[available, ]
cat("Transcripts in rates matrix:", nrow(fanconi_transcripts), "\n")

fanconi_rates <- tip_rates[, fanconi_transcripts$ensembl_transcript_id, drop = FALSE]
colnames(fanconi_rates) <- fanconi_transcripts$Gene

gene_order    <- loading_df$Gene[loading_df$Gene %in% colnames(fanconi_rates)]
species_order <- cl_rumsptimetr$tip.label

fanconi_rates <- fanconi_rates[species_order, gene_order, drop = FALSE]

# ── Panel A: PC1 loading bar chart ───────────────────────────────────────────

p_bar <- loading_df %>%
  filter(Gene %in% gene_order) %>%
  mutate(Gene = factor(Gene, levels = rev(gene_order))) %>%
  ggplot(aes(x = Loading, y = Gene, fill = Loading > 0)) +
  geom_col(show.legend = FALSE) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey30") +
  scale_fill_manual(values = c("TRUE" = "#D55E00", "FALSE" = "#56B4E9")) +
  labs(x = "PC1 loading", y = NULL, title = "PC1 loadings — Fanconi genes") +
  theme_minimal() +
  theme(
    axis.text.y  = element_text(size = 10, face = "italic"),
    axis.title.x = element_text(size = 10),
    plot.title   = element_text(size = 12, face = "bold"),
    panel.grid.major.y = element_blank()
  )

# ── Panel B: Heatmap ─────────────────────────────────────────────────────────

dom_status <- ifelse(rownames(fanconi_rates) %in% domesticates,
                     "Domesticated", "Wild")

col_fun <- colorRamp2(
  quantile(fanconi_rates, c(0.05, 0.5, 0.95), na.rm = TRUE),
  c("#440154FF", "#21908CFF", "#FDE725FF")
)

ht <- Heatmap(
  t(fanconi_rates),
  name            = "dN/dS",
  col             = col_fun,
  cluster_rows    = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  row_names_side  = "left",
  row_names_gp    = gpar(fontsize = 10, fontface = "italic"),
  column_title    = "Species (tree order)",
  row_title       = NULL,
  top_annotation  = HeatmapAnnotation(
    Status = dom_status,
    col    = list(Status = c("Domesticated" = "#D55E00", "Wild" = "grey80")),
    show_annotation_name = FALSE
  ),
  heatmap_legend_param = list(title = "dN/dS", direction = "horizontal")
)

# ── Save ─────────────────────────────────────────────────────────────────────

ggsave(file.path(output_dir, "fanconi_pc1_loadings.svg"),
       plot = p_bar, width = 4, height = 5)
ggsave(file.path(output_dir, "fanconi_pc1_loadings.pdf"),
       plot = p_bar, width = 4, height = 5)

svg(file.path(output_dir, "fanconi_heatmap.svg"), width = 8, height = 5)
draw(ht, heatmap_legend_side = "bottom")
dev.off()

pdf(file.path(output_dir, "fanconi_heatmap.pdf"), width = 8, height = 5)
draw(ht, heatmap_legend_side = "bottom")
dev.off()

cat("Saved to", output_dir, "\n")
