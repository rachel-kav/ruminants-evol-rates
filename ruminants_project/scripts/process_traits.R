
process_traits <- function(data, bio_traits_data, pc_column) {  
  # Extract PCA clock space and phylogenetic tree
  pca_clock <- data$pca.clock.space
  branch_loadings <- pca_clock$empPCA$rotation
  phylo_tree <- data$median.clock.tree
  
  # Get the PCA column specified
  pc_values <- branch_loadings[, pc_column]
  
  # Get tip information from the phylogenetic tree
  num_tips <- length(phylo_tree$tip.label)
  edges <- phylo_tree$edge
  tip_branch_indices <- which(edges[, 2] <= num_tips)  # Identify tip edges
  
  # Filter PCA values to tips only
  tip_loadings <- pc_values[tip_branch_indices]
  names(tip_loadings) <- phylo_tree$tip.label
  
  # Create a data frame for tip loadings
  tip_loadings_df <- data.frame(
    Species = names(tip_loadings),
    Loadings = as.numeric(tip_loadings)
  )
  
  # Reorder tip loadings to match the bio traits species names
  tree_names <- bio_traits_data$Species
  tip_loadings_df <- tip_loadings_df %>%
    mutate(Species = factor(Species, levels = tree_names)) %>%
    arrange(Species)
  
  # Join tip loadings with biological traits data
  traits_rates <- bio_traits_data %>%
    left_join(tip_loadings_df, by = "Species") 
  
  # Convert to data frame and set Species as row names
  traits_rates <- as.data.frame(traits_rates)
  rownames(traits_rates) <- traits_rates$Species
  
  # Optionally, remove the Species column if no longer needed
  traits_rates$Species <- NULL
  
  return(traits_rates)
}

method_vector <- c(
  "pmm",  # For continuous variables, Body_size_g
  "pmm",  # For another continuous variable, Generation_time_years
  "pmm",  # For continuous variables, Longevity_years
  "rf",  # For continuous variables, Chromosome_number #flag
  "pmm",  # For continuous variable, Heterozygosity
  "pmm",  # For another continuous variable, Group_size_mean
  "pmm",  # For another continuous variable, Body_size_ratio
  "pmm" # For continuous variable, loadings
  )
