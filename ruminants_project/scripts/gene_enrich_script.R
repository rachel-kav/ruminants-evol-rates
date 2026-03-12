# Over-representation analysis (ORA) for ClockstaRX PCA results
# Tests whether KEGG pathways are over-represented in the top/bottom %
# of genes ranked by PC loading values

library(clusterProfiler)
library(org.Bt.eg.db)
library(dplyr)
library(biomaRt)

process_ora <- function(gene_list, dataset, pca_column, percentage, output_prefix = "output",
                        output_dir = ".", biomart_cache = NULL) {

  if (!is.null(biomart_cache)) {
    gene_mappings <- biomart_cache$gene_mappings
    gene_ids <- biomart_cache$gene_ids
  } else {
    # Fallback: fetch from BioMart if no cache provided
    mart <- useEnsembl("ensembl", dataset = "btaurus_gene_ensembl")
    gene_mappings <- getBM(
      attributes = c("ensembl_transcript_id", "ensembl_gene_id"),
      filters = "ensembl_transcript_id",
      values = gene_list,
      mart = mart
    )
    colnames(gene_mappings) <- c("ENSEMBLTRANS", "ENSEMBL")
    gene_ids <- getBM(
      attributes = c("ensembl_gene_id", "entrezgene_id", "external_gene_name"),
      filters = "ensembl_gene_id",
      values = gene_mappings$ENSEMBL,
      mart = mart
    )
    colnames(gene_ids) <- c("ENSEMBL", "ENTREZID", "SYMBOL")
  }

  # Log unmapped transcripts
  unmapped <- gene_list[!(gene_list %in% gene_mappings$ENSEMBLTRANS)]
  writeLines(unmapped, file.path(output_dir, paste0(output_prefix, "_unmapped_transcripts.txt")))

  # Extract PC loadings from weighted PCA
  pca_data <- dataset@.Data[[8]]
  stopifnot("empPCA" %in% names(pca_data), "x" %in% names(pca_data$empPCA))
  rank <- pca_data$empPCA$x

  if (!pca_column %in% colnames(rank)) {
    stop(paste0("PCA column '", pca_column, "' not found. Available: ",
                paste(colnames(rank), collapse = ", ")))
  }
  pc_vals <- rank[, pca_column]

  # Combine PC values with transcript IDs and merge gene mappings
  gene_trans_rank <- data.frame(ENSEMBLTRANS = gene_list, rank = pc_vals)
  gene_rank_mapped <- left_join(gene_trans_rank, gene_mappings, by = "ENSEMBLTRANS")

  # Sort by rank, remove NAs and duplicate genes
  gene_rank_mapped <- gene_rank_mapped[order(-gene_rank_mapped$rank), ]
  gene_rank_mapped <- gene_rank_mapped[!is.na(gene_rank_mapped$ENSEMBL), ]
  gene_rank_mapped <- gene_rank_mapped[!duplicated(gene_rank_mapped$ENSEMBL), ]

  gene_ranked <- left_join(gene_rank_mapped, gene_ids, by = "ENSEMBL")
  gene_ranked <- gene_ranked[order(-gene_ranked$rank), ]
  gene_ranked <- gene_ranked[!duplicated(gene_ranked$ENTREZID), ]
  gene_ranked <- gene_ranked[!is.na(gene_ranked$ENTREZID), ]

  # Select top and bottom % by PC loading
  n <- floor(nrow(gene_ranked) * percentage)

  top <- head(gene_ranked, n)
  gg_top <- setNames(top$rank, top$ENTREZID)
  gg_top <- sort(gg_top, decreasing = TRUE)

  bottom <- tail(gene_ranked, n)
  gg_bot <- setNames(bottom$rank, bottom$ENTREZID)
  gg_bot <- sort(gg_bot, decreasing = TRUE)

  return(list(
    top = top,
    bottom = bottom,
    gg_top = gg_top,
    gg_bot = gg_bot
  ))
}
