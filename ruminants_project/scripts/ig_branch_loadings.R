setwd("/Users/qjs599/Desktop/ruminants")

library(ape)
library(ggplot2)

load("ruminants_project/data/clockstarx_results/crxig_25.11.RData")
load("ruminants_project/data/trs.Rdata")

cl_rumsptimetr <- drop.tip(rumsptimetr, "KillerWhal")

pca_clock <- crxig$pca.clock.space
branch_loadings <- pca_clock$empPCA$rotation

tree <- cl_rumsptimetr

branch_labels <- sapply(1:nrow(branch_loadings), function(i) {
  branch_nodes <- tree$edge[i, ]
  tip_index <- branch_nodes[2]
  if(tip_index <= length(tree$tip.label)) {
    tree$tip.label[tip_index]
  } else {
    paste0("", tip_index)
  }
})

domesticates <- c("goat", "Sheep", "Yak", "Cattle", "Reindeer")

for (i in c(1, 2, 3, 4)) {
  df_tmp <- data.frame(
    Branch = branch_labels,
    PC = branch_loadings[, paste0("PC", i)]
  )
  df_tmp$Domesticated <- ifelse(df_tmp$Branch %in% domesticates, "Domesticated", "Wild")

  p <- ggplot(df_tmp, aes(x = reorder(Branch, PC), y = PC, fill = Domesticated)) +
    geom_bar(stat = "identity", color = "black") +
    scale_fill_manual(values = c("Domesticated" = "#E69F00", "Wild" = "skyblue")) +
    geom_text(aes(label = Branch), hjust = 1.1, size = 1.5) +
    labs(
      x = "Branch",
      y = paste0("PC", i, " Loading"),
      title = paste0("IG Branch Loadings for PC", i)
    ) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    coord_flip()

  ggsave(
    filename = paste0("ruminants_project/outputs/fig/ig_branch_loadings_PC", i, ".pdf"),
    plot = p, width = 8, height = 6
  )
  ggsave(
    filename = paste0("ruminants_project/outputs/fig/ig_branch_loadings_PC", i, ".jpg"),
    plot = p, width = 8, height = 6
  )
}

cat("IG branch loading plots saved for PC1, PC2, PC3, PC4\n")
