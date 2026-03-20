#plotting the chromosome frequency in clockstarx pcs for intergenic regions - full sample
setwd("/Users/qjs599/Desktop/ruminants")

library(ape)
library(tidyverse)
library(readr)
library(phylolm)
library(ClockstaRX)
library(mice)
library(ggplot2)
library(pheatmap)

load("ruminants_project/data/ruminants_trees.Rdata")
load("ruminants_project/data/clockstarx_results/crxig_25.11.RData") #4 pcs

clock <- crxig$weighted.pca.clock.space
names <- names(rumrand)
x <- clock$empPCA$x

chroms <- sub("_.*$", "", names)

#create data frame for chromosome number and pcs
pc_data <- data.frame(chromstab = chroms, PC1 = x[,1], PC2 = x[,2], PC3 = x[,3], PC4 = x[,4])

chroms <- unique(pc_data$chromstab)

# Initialize matrices to store p-values
chrompcdnhigh <- matrix(NA, nrow = length(chroms), ncol = 4, dimnames = list(chroms, paste0("PC", 1:4)))
chrompcdnlow  <- matrix(NA, nrow = length(chroms), ncol = 4, dimnames = list(chroms, paste0("PC", 1:4)))

for(i in 1:4){
    rates <- pc_data[, paste0("PC", 1:4)]
    hi_idx <- which(rates[, i] > quantile(rates[, i], 0.8)) #top 20%
    lo_idx <- which(rates[, i] < quantile(rates[, i], 0.2)) #bottom 20%
    pchigh <- pc_data$chromstab[hi_idx]
    pclow  <- pc_data$chromstab[lo_idx]
	for(j in 1:length(chroms)){
        expected <- sum(pc_data$chromstab == chroms[j]) / nrow(pc_data)
        chrompcdnhigh[j, i] <- binom.test(sum(pchigh == chroms[j]), length(pchigh), p = expected, alternative = "greater")$p.value
        chrompcdnlow[j, i]  <- binom.test(sum(pclow == chroms[j]),  length(pclow),  p = expected, alternative = "greater")$p.value
    }
    chrompcdnhigh[, i] <- p.adjust(chrompcdnhigh[, i], method = "fdr")
    chrompcdnlow[, i]  <- p.adjust(chrompcdnlow[, i],  method = "fdr")
}

# Order both matrices by chromosome number
chrom_order <- order(as.numeric(sub("chr", "", rownames(chrompcdnhigh))))
chrompcdnhigh_ord <- chrompcdnhigh[chrom_order, ]
chrompcdnlow_ord  <- chrompcdnlow[chrom_order, ]

# Top 20% - log p-value heatmap
svg("ruminants_project/outputs/fig/pheatmap_dom_top.svg", width = 3, height = 12)
pheatmap(
    log(chrompcdnhigh_ord + 1e-6),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    fontsize_number = 10,
    angle_col = 90,
    main = "Intergenic regions - top 20%",
    border_color = NA,
    color = colorRampPalette(RColorBrewer::brewer.pal(9, "Reds"))(100))
dev.off()

# Top 20% - significance heatmap
sig_high <- chrompcdnhigh_ord <= 0.05
sig_high_num <- matrix(as.numeric(sig_high), nrow = nrow(sig_high), dimnames = dimnames(sig_high))

svg("ruminants_project/outputs/fig/pheatmap_dom_top_sig.svg", width = 10, height = 10)
pheatmap(
    sig_high_num,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    display_numbers = matrix(ifelse(sig_high, "TRUE", "FALSE"), nrow = nrow(sig_high)),
    fontsize_number = 8,
    angle_col = 90,
    main = "Significant enrichment (FDR < 0.05) - top 20%",
    border_color = "grey80",
    legend = FALSE,
    color = c("white", "#D73027"))
dev.off()

# Bottom 20% - log p-value heatmap
svg("ruminants_project/outputs/fig/pheatmap_dom_low.svg", width = 4, height = 12)
pheatmap(
    log(chrompcdnlow_ord + 1e-6),
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    fontsize_number = 10,
    angle_col = 90,
    main = "Intergenic regions - bottom 20%",
    border_color = NA,
    color = colorRampPalette(RColorBrewer::brewer.pal(9, "Reds"))(100))
dev.off()

# Bottom 20% - significance heatmap
sig_low <- chrompcdnlow_ord <= 0.05
sig_low_num <- matrix(as.numeric(sig_low), nrow = nrow(sig_low), dimnames = dimnames(sig_low))

svg("ruminants_project/outputs/fig/pheatmap_dom_low_sig.svg", width = 10, height = 10)
pheatmap(
    sig_low_num,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    display_numbers = matrix(ifelse(sig_low, "TRUE", "FALSE"), nrow = nrow(sig_low)),
    fontsize_number = 8,
    angle_col = 90,
    main = "Significant enrichment (FDR < 0.05) - bottom 20%",
    border_color = "grey80",
    legend = FALSE,
    color = c("white", "#D73027"))
dev.off()
