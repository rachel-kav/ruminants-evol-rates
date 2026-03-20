#mean tree length, rrt cov, gc content across chromosomes - full sample
library(ggplot2)
library(ape)
library(tidyverse)
library(patchwork)
library(viridis)

load("ruminants_project/data/clockstarx_results/crxig_25.11.RData")
load("ruminants_project/data/ruminants_trees.Rdata")

chrom_names <- names(rumrand)
chrom_id <- sub("_.*", "", chrom_names)
trees_by_chr <- split(rumrand, chrom_id) #split trees by chrom

###1

#mean tree length calculation across chromsomes
mean_len <- sapply(trees_by_chr, function(tree_list) {
  mean(sapply(tree_list, function(tr) sum(tr$edge.length)))
})

#plot mean tree lengths
chr_order <- order(as.numeric(sub("chr", "", names(mean_len))))

# Convert mean_len to a data frame
df_len <- data.frame(
  Chromosome = names(mean_len),
  MeanLength = mean_len
)

# Flip order so chr1 is on top
df_len$Chromosome <- factor(df_len$Chromosome, levels = rev(names(mean_len[order(as.numeric(sub("chr", "", names(mean_len))))])))

len <- ggplot(df_len, aes(x = Chromosome, y = MeanLength)) +
  geom_col(fill= "#440154FF") +
  theme_minimal() +
  coord_flip(ylim = c(0.8, 1.1)) +
  xlab(NULL) +
  ylab("Mean evolutionary change") +
  theme(
    axis.text.y = element_blank(),
    panel.grid.minor = element_blank()
  )

###2

#rrt cov across chromosomes

source("ruminants_project/scripts/rrt_cov.R")

rrt_covs <- sapply(trees_by_chr, function(tree_list) {
  mean(sapply(tree_list, rtt.cov))
})

# Convert rrt_covs to a data frame
df_rrt <- data.frame(
  Chromosome = names(rrt_covs),
  RRT_Cov = rrt_covs
)
df_rrt <- df_rrt[order(as.numeric(sub("chr", "", df_rrt$Chromosome))), ]

rtt <- ggplot(df_rrt, aes(x = Chromosome, y = RRT_Cov)) +
  geom_col(fill = "#31688EFF") +
  theme_minimal() +
  coord_flip(ylim = c(0.47, 0.49)) +
  xlab(NULL) +
  ylab("Deviation from molecular clock (RRT cov)") +
  theme(
    axis.text.y = element_blank(),
    panel.grid.minor = element_blank()
  )

###3

#gc content across chromosomes
load("ruminants_project/data/clockstarx_results/gc_content_df.RData")

gc_df <- gc_df[order(as.numeric(sub("chr", "", gc_df$chromosome))), ]

gc_df$chromosome <- factor(
  gc_df$chromosome,
  levels = rev(gc_df$chromosome)
)

gc <- ggplot(gc_df, aes(x = chromosome, y = mean_GC)) +
  geom_col(fill = "#FDE725FF") +
  theme_minimal() +
  coord_flip(ylim = c(0.3, 0.5)) +
  xlab(NULL) +
  ylab("GC content") +
  theme(
    axis.text.y = element_blank(),
    panel.grid.minor = element_blank()
  )

plot <- len + rtt + gc + plot_layout(ncol = 3)

ggsave(plot, file = "ruminants_project/outputs/fig/chr_fig.svg", width=6, height=12)

ggsave(plot, file = "ruminants_project/outputs/fig/chr_fig.png", width=8, height=12)
