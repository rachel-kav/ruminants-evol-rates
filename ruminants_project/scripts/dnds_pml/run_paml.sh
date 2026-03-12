#!/bin/bash

# Path to the directory containing your phy and tree files
input_dir="/home/rachel/ruminants_paml/6406-phy-tree"

# Output directory where results will be saved
output_dir="/home/rachel/ruminants_paml/clean-paml-output-ruminants-23.07.25"

# Full path to the control template file
control_file="/home/rachel/ruminants_paml/paml/paml-4.10.7/ruminants_dnds/clean_dnds_control.ctl"

# Full path to the codeml binary
codeml_bin="/home/rachel/ruminants_paml/paml/paml-4.10.7/bin/codeml"

# Maximum number of parallel jobs
max_jobs=8
current_jobs=0  # Counter for currently running jobs

# Ensure output directory exists
mkdir -p "$output_dir"

# Loop over each .phy file in the input directory
for phy_file in "$input_dir"/*.phy; do
    # Extract the base filename without the extension
    base_name=$(basename "$phy_file" .fasta.phy)

    # Define the corresponding tree file path
    tree_file="$input_dir/$base_name.tre"
    
    # Create a separate directory for each base name
    run_dir="$output_dir/$base_name"
    mkdir -p "$run_dir"

    output_file="$run_dir/$base_name.mlc"

    # Skip if output already exists
    if [[ -f "$output_file" ]]; then
        echo "Skipping $base_name: analysis already completed."
        continue
    fi

    echo "Running codeml for $base_name in $run_dir"

    # Copy and modify the control file
    control_file_path="$run_dir/$base_name.ctl"
    cp "$control_file" "$control_file_path"

    sed -i "s|<alignment_file>|$phy_file|g" "$control_file_path"
    sed -i "s|<tree_file>|$tree_file|g" "$control_file_path"
    sed -i "s|<output_file>|$run_dir/$base_name.mlc|g" "$control_file_path"

    # Run codeml in the background from the correct directory
    (cd "$run_dir" && yes | "$codeml_bin" "$base_name.ctl") &

    # Increment the job counter
    ((current_jobs++))

    # Wait if the max number of jobs is reached
    if [[ $current_jobs -ge $max_jobs ]]; then
        wait -n  # Wait for any background job to finish
        ((current_jobs--))
    fi
done

# Wait for all remaining jobs to finish
wait

echo "All codeml analyses are complete!"
