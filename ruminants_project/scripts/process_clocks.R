process_clock_analysis <- function(data, bio_traits, phylo_tree) {
  # Load the rates matrix from the input data
  rates_matrix <- data@.Data[[1]]
  
  # Access the imputed clocks rates matrix
  imputed_clocks <- data$imputed.clocks
  
  # Get phylo tree and identify tip branches
  num_tips <- length(phylo_tree$tip.label)
  edges <- phylo_tree$edge
  tip_edges <- edges[edges[, 2] <= num_tips, ]
  tip_branch_indices <- which(edges[, 2] <= num_tips)
  
  # Subset rates matrix to keep only tip branches
  tip_rates_matrix <- rates_matrix[, tip_branch_indices]
  
  # Get tip labels
  tip_labels_in_tree <- phylo_tree$tip.label
  
  # Calculate mean rates for each tip branch
  mean_rates <- colMeans(tip_rates_matrix, na.rm = TRUE)
  names(mean_rates) <- tip_labels_in_tree
  mean_rates <- enframe(mean_rates, name = "Species", value = "rate") # Convert to data frame
  
  # Order tree to match bio_traits
  tree_names <- bio_traits$`Species`
  phylo_tree$tip.label <- phylo_tree$tip.label[match(tree_names, phylo_tree$tip.label)]
  # Order species in mean_rates to match bio_traits
  mean_rates <- mean_rates %>%
    mutate(Species = factor(Species, levels = tree_names)) %>%
    arrange(Species)
  
  # Join rates data to bio_traits data
  traits_rates <- bio_traits %>%
    left_join(mean_rates, by = "Species")
  traits_rates_df <- as.data.frame(traits_rates)
  
  # Set Species as row names
  rownames(traits_rates_df) <- traits_rates_df$Species
  
  # Remove unnecessary columns
  traits_rates_df$Species <- NULL
  traits_rates_df$Scientific_name <- NULL
  # Return the processed data frame
  return(traits_rates_df)
}

#imputation

method_vector <- c(
  "pmm",  # For continuous variables, Body_size_g
  "pmm",  # For another continuous variable, Generation_time_years
  "pmm",  # For continuous variables, Longevity_years
  "rf",  # For discrete variables, Chromosome_number #flag
  "pmm",  # For continuous variable, Heterozygosity
  "pmm",  # For another continuous variable, Group_size_mean
  "pmm",  # For another continuous variable, Body_size_ratio
  "pmm" # For continuous variable, rate
  )

