#!/bin/bash


# Create the file to add all of the combined sequences and name it combined_sequences
output_file="working_directory/combined_sequences.fasta"

# Start with an empty output file aka clear out the file
> "$output_file"

# Loop through each outlet directory
for sequences_by_outlet in outlet_*; do

    # Get the outlet name; extract the directory name without its parent path (outlet_01, etc. ])
    outlet_name=$(basename "$sequences_by_outlet")

    # Find all FASTA files within that outlet
    find "$sequences_by_outlet" -type f -iname "*.fasta" -print0 |
    while IFS= read -r -d '' fasta_file; do

        # Add the outlet name to each FASTA header by identifying lines beginning with >
        awk -v outlet="$outlet_name" '
        /^>/ {
            sub(/^>/, ">" outlet "_")
        }
        {print}
        ' "$fasta_file" >> "$output_file"

    done
done
