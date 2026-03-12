#extract gc content from alignments
#create figures
library(ape)
library(ggplot2)
library(tidyverse)

#gc content
source("ruminants_project/scripts/gc_content.R")
aln_dir <- "/Users/qjs599/Desktop/ruminants/ruminants_project/data/ig_aln"
files <- list.files(aln_dir, pattern="\\.phy$", full.names=TRUE)

for (f in files) {
  aln <- read.dna(f, format="sequential")
  aln <- aln[!rownames(aln) %in% "KillerWhal", , drop=FALSE]  # remove the outgroup
  write.dna(aln, file=f, format="sequential")  # overwrite the file
}

for (f in files) {
  aln <- read.dna(f, format="sequential")
  aln <- aln[!rownames(aln) %in% "KillerWhale", , drop=FALSE]  # remove the outgroup
  write.dna(aln, file=f, format="sequential")  # overwrite the file
}

#################################################################

gc_df <- data.frame(file = character(0), GC_content = numeric(0))

for (f in files) {
  aln <- read.dna(f, format="sequential")
  gc <- tryCatch(GC.content(aln), error = function(e) NA)
  gc_df <- rbind(gc_df, data.frame(file = basename(f), GC_content = gc))
}

gc_df <- gc_df %>%
  mutate(chromosome = str_extract(file, "chr[0-9XY]+")) %>%  # extract chromosome
  group_by(chromosome) %>%
  summarise(mean_GC = mean(GC_content, na.rm = TRUE))

gc_df
save("gc_df", file="ruminants_project/data/clockstarx_results/gc_content_df.RData")
