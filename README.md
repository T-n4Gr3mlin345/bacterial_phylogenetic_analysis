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

**Package Installation**
`if (!require(remotes)) {
  install.packages("remotes")
}
remotes::install_github("evo-palaeo/treesurgeon")
library(treesurgeon)`

**Rationale and Reflection**
Both raw genetic distances and distances calculated using the Jukes-Cantor (JC69) substitution model was investigated. JC69 was subsequently selected as a simple substitution model that accounts for multiple substitutions occurring at the same site. It assumes equal nucleotide frequencies and equal substitution rates between nucleotides.

PCoA was performed using `cmdscale()` to represent the genetic distance matrix. Ten principal coordinates were used (k=10) to allow sequence relationships to be investigated across multiple dimensions. K-means clustering was used to group bacterial sequences according to their genetic similarities. The number of clusters producing the highest mean silhouette width was selected as the optimal clustering solution.The final cluster assignments were incorporated into the PCoA dataset and used to visualise the distribution of bacterial sequences across the identified groups. These assignments were subsequently used to guide representative sequence selection for downstream protein identification and phylogenetic analysis.

Cluster centroids were then calculated to identify representative sequences that best reflected the overall distribution of sequences. The centroid represented the mean PCoA coordinate of all sequences assigned to a cluster. Then, the euclidean distances between each sequence and their corresponding centroid was calculated, and the sequence with the smallest distance to the centroid was selected as the representative. This approach was chosen to prioritise centrally positioned sequences, which were assumed to reflect the overall genetic characteristics of the cluster, rather than selecting sequences randomly. 

## 3. Predict ORF and Translate 
**Objective:** Translate the representative nucleotide sequences into amino acid sequences and identify the corresponding open reading frames (ORFs).

Software Dependencies:
1. Python
2. Biopython, with the following modules
    - Bio.SeqIO - to read and write FASTA files
    - Bio.Seq - to manipulate nucleotide sequences, generate reverse complements and perform translation
    - Bio.SeqRecord - to create and store the resulting protein sequences


**Rationale and Reflection**
For each nucleotide, both the original forward strand and its reverse complement were examined. This is because protein-coding sequences can occur on either DNA strand, and thus, examining both directions reduces the likelihood of overlooking a potential protein-coding region in the sequence. Each strand was translated in three possible reading frames, which resulted in six reading frames being examined per sequence given that we are examining both directions.


Each reading frame was then translated using Biopython's `translate ()` function, with `to_stop = FALSE` being used to keep the STOP codons in the translated sequence. It was decided to keep the STOP codons in because they are then subsequently used to separate the translated sequences into continuous amino acid fragments. Once split at the STOP codons, the longest fragment was then identified in each reading frame using Python's `max ()` function. This is intended to stop the likelihood of selecting a translated sequence containing internal STOP codons.

The selected amino acid sequence was stored as a new SeqRecord object. Finally, all translated sequences were written to translated.fas using `SeqIO.write ()` in FASTA format. This output was then used as the input for subsequent BLASTP searches.


## 4. BLASTP
**Objective:** Identify the likely taxonomic identity of the representative bacterial sequences and gather reference sequences for phylogenetic reconstruction.

Software Dependencies:
1. NCBI BLASTP

**How to Run**
Enter each of the representative sequences individually, ensuring that the database is set to Non-redundant (nr). The nr database was selected as it provides a broad coverage of protein sequences, whilst reducing duplicates ensuring that the searches are more efficient and easier to interpret.

Given that all BLASTP results had a query coverage of 100%, reference sequences were selected using a percentage identity threshold of ≥85%. Furthermore, to provide taxonomic breadth, one reference sequence was selected based on high sequence similarity, with 100% identity and query coverage. The remaining three reference sequences were another species within the same genus, allowing for the inclusion of species-level variation. However, in the event where limited species were available, reference sequences were selected based on being different strains of the species, and the limited taxonomic and sequence diversity were acknowledged as a limitation of the dataset.

The FASTA amino acid sequences were then manually copied and added to the FASTA file containing the translated representative sequences, and the headers were manually cleaned up and adjusted. This was done manually given the limited number of reference sequences and thus the perceived limited amount of manual effort. 


## 5. MAFFT Alignment
**Objective:** Align the amino acid sequences in preparation for phylogenetic reconstruction.

Software Dependencies:
1. Mafft

**How to Run**
Open a Bash terminal and check whether MAFFT is available:
`mafft --version`

The university's HPC system was used to run MAFFT, as the software was already installed and accessible through environment modules. The appropriate module was loaded using the following command:
`module avail mafft`
`module load mafft`

Navigate to the directory containing the input FASTA file and then run MAFFT using the following command:
`mafft --auto translated.fas > aligned_bacterial_seq.fas`


## 6. Phylogenetic Reconstruction
**Objective:** Construct a phylogenetic tree to investigate the evolutionary relationships between bacterial sequences.

Software Dependencies:
1. R
2. tree surgeon - calculate amino acid distances and Phylogenetic tree input preparation

**Package Installation**
`if (!require(remotes)) {
  install.packages("remotes")
}
remotes::install_github("evo-palaeo/treesurgeon")
library(treesurgeon)`

**Rationale and Reflection**
Amino acid sequences were calculated to quantify the degree of sequence divergence between bacterial taxa, which were then subsequently used to construct a distance-based phylogenetic tree.

The phylogenetic tree was rooted using Anaerolineales bacterium MIQ446149.1 as an outgroup as, based on research by Hug et al. (2016), it sat within the phylum **Chloroflexota** and thus represented a sufficiently distinct bacterial lineage. Furthermore, the selected sequence encodes the beta subunit of DNA-directed RNA polymerase, allowing comparison of homologous protein sequences across the ingroup and outgroup.

Maximum-Likelihood analysis was performed using Whelan and Goldman (WAG) amino acid substitution. Given that WAG is an empirical substitution model which accounts for differences in evolutionary rates of amino acid substitutions, it provides a more biologically informed representation of protein sequence evolution. Therefore, it allowed the evaluation of the likelihood of alternative phylogenetic tree topologies. 

The initial NJ tree was used as the starting topology, which was subsequently optimised using Nearest Neighbour Interchange (NNI) to explore alternative branching arrangements and improve the likelihood of the inferred tree.

Finally, 1000 bootstrap psuedoreplicates were generated to assess the consistency of the inferred clades. Bootstrap support values were subsequently mapped onto the nodes of the rooted tree to indicate the reliability of the branching relationship.

