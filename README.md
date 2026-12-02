# bacterial_phylogenetic_analysis
A bioinformatics project investigating bacterial evolutionary relationships through comparative analysis of unidentified bacterial sequences. Uses Python, Biopython, BLASTP, MAFFT and R to translate and analyse sequences, identify homologues, perform multiple sequence alignment and construct a rooted neighbour-joining phylogenetic tree.

# 1. FASTA File Preparation
**Objective:** Combine individual FASTA files from different food outlets into a single FASTA file while keeping the original outlet information associated with each sequence.

Software Dependencies: 
1. Bash

**How to Run:** Save the script as combined_one.sh in the working directory. Open the terminal and navigate to the directory containing the script. Before executing it, grant the file permission to run:
`chmod +x combine_one.sh`
Execute the script using:
`./combine_one.sh`

The script assumes that the project directory contains folders named outlet_* and that there is a working_directory folder exists to store the combined FASTA files.
**Rationale and Reflection**
Bash was selected to automate the preparation and organisation of the bacterial sequence dataset. Given that the original FASTA files were distributed across multiple food outlet directories, manually combining the files would have been time-consuming and could have introduced inconsistencies during data handling.

The `for` loop was used to repeat and loop through each outlet directory, while `find` repeatedly located FASTA files within the respective directories, based on the suffix .fasta. The `basename` command extracted the outlet directory name, allowing the original sample source to be incorporated into the sequence identifiers.

The awk command was used to modify FASTA headers by appending the corresponding outlet identifier to each sequence header.

# 2. Sequence Distance Analysis and PCoA
**Objective:** Calculate pairwise genetic distances between bacterial sequences and investigate patterns of genetic similarity using PCoA. 

Software Dependencies:
1. R
2. ggplot2 - visualization of PCoA result
3. dplyr - manipulation and organisation of data
4. treesurgeon - calculate genetic distances and PCoA input preparation
5. cluster - silhouette analysis to assess clustering
6. 
