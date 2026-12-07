# Step-by-step workflow

This is a fictional teaching exercise. The outlets, cases and sequence labels do not describe a real incident. The report remains a local draft and has not been uploaded to GitHub.

## 1. Combine the outlet FASTA files

From the project root, run:

```bash
bash scripts/prepare_data.sh
```

The script reads FASTA files from the eight outlet folders, adds the outlet name to each sequence identifier, and writes the combined file to `results/all_sequences.fasta`. There should be 100 sequences.

## 2. Align the DNA and calculate distances and PCoA

```bash
mafft --auto results/all_sequences.fasta > results/all_aligned.fasta
Rscript scripts/cluster_sequences.R
```

MAFFT aligns the DNA sequences. The R script calculates pairwise JC69 distances with `ape::dist.dna`, then runs PCoA with `cmdscale`, retaining ten coordinates. PCoA axes 1 and 2 explain 64.2% and 13.7% of positive eigenvalue variation.

## 3. Compare k-means groups and check outlet distribution

The R script applies k-means to the ten PCoA coordinates with `nstart=25` and seed 123. It compares mean silhouette widths for `k=2` to `k=10`; higher scores generally indicate tighter, better-separated groups.

The highest tested score was at `k=5` (0.817); the next highest was at `k=9` (0.713). The five groups contain 17, 17, 22, 22 and 22 sequences. The representative for each group is the member with the highest silhouette width.

Outputs include `results/silhouette_scores.csv`, `results/sequence_groups.csv`, `results/representatives.csv` and the group PCoA figure. Group 2 contains nine sequences from `outlet_01` and eight from `outlet_02`, and none from the other outlets.

## 4. Translate the representative DNA sequences

```bash
python3 scripts/predict_orfs.py
```

Following the class Biopython example, the script checks the three forward reading frames, translates them and keeps the longest stop-free segment. The candidate protein sequences are saved to `results/representative_proteins.faa`. The script does not check the reverse strand or confirm complete start and stop boundaries, so these are candidate fragments rather than confirmed complete ORFs.

## 5. Run BLASTP on the NCBI website

Open NCBI Protein BLAST. Paste the five sequences from `results/representative_proteins.faa`, select BLASTP and the ClusteredNR database, and run the search. For each sequence, inspect the hit description, identity, query cover and E-value. Record the best named match in `results/current_blastp_summary.csv`.

All five current matches are annotated as DNA-directed RNA polymerase subunit beta (RpoB). The Group 2 representative's named match to *Staphylococcus aureus* has 99.83% identity, 100% query cover and a displayed E-value of 0.0. Similarity alone does not prove species identity, pathogenicity or causation. Database results can change, so repeat the checks when rerunning the analysis.

## 6. Prepare reference proteins and build the rooted tree

The reference accessions and selection notes are listed in `results/reference_selection.csv`. Look up each accession in UniProt, export the FASTA sequence, and combine the four references for each group plus the *E. coli* K-12 outgroup (P0A8V2) in `results/reference_proteins.faa`. Keep the accessions and organism names in sequence headers.

Then run:

```bash
python3 scripts/assemble_phylogeny.py
mafft --auto results/phylogeny_sequences.faa > results/phylogeny_aligned.fasta
OUTGROUP=outgroup_P0A8V2_Escherichia_coli Rscript scripts/phylogeny.R
```

MAFFT aligns the proteins. R `ape` calculates amino-acid p-distances, builds a neighbor-joining tree, roots it with the outgroup and performs 50 alignment-site bootstrap replicates. The tree image, Newick tree and bootstrap table are saved as `results/rooted_phylogeny.png`, `results/rooted_phylogeny.nwk` and `results/phylogeny_bootstrap_support.csv`.

Compare the tree with the BLASTP results. Some genus-level suggestions differ between the two; report broader taxonomic relationships where the evidence does not resolve a genus clearly.

## 7. Export the PCoA plots from RStudio

1. Open the project in RStudio and set the working directory to the project root.
2. In the Console, run `source("scripts/cluster_sequences.R")`.
3. Enter `p1` to display the plot coloured by outlet. In the Plots pane choose **Export → Save as Image** and save to `results/pcoa_by_outlet.png`.
4. Enter `p2` and export the group-coloured plot to `results/pcoa_by_group.png`.

## 8. Interpret the results carefully

The simulation suggests prioritising `outlet_01` and `outlet_02` for follow-up because Group 2 occurs only in those samples and its representative is closely matched to *S. aureus*. It does not show that this organism caused the cases or that either outlet was the source. A single-gene analysis cannot replace genome-wide comparison, toxin testing or epidemiological investigation.
