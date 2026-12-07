# Bristol Simulated Foodborne Outbreak Sequence Analysis

This teaching simulation analyses 100 bacterial DNA sequences from eight fictional food outlets (`outlet_01`–`outlet_08`). It is not a real outbreak investigation. The analysis identifies five sequence groups and compares one representative protein from each group with database matches and reference sequences. A conserved single gene can suggest taxonomic relationships, but cannot prove that an organism caused illness or identify the source of an outbreak.

## Project files

- `data/sequences_by_outlet/`: input FASTA files grouped by outlet.
- `scripts/`: Bash, R and Python/Biopython scripts used in the workflow.
- `results/`: combined and aligned sequences, group assignments, BLASTP summary, figures and tree files.
- `WORKFLOW.md`: step-by-step instructions, including the manual steps.
- `report/report.md`: local report draft for author review. It is not included in this GitHub repository pending approval.

## Software requirements

- Bash
- Python 3 and Biopython 1.85
- MAFFT 7.526
- R 4.6.1 with `ape` 5.8.1, `cluster` 2.1.8.2 and `ggplot2` 4.0.3
- Internet access for NCBI Protein BLAST and UniProt

## Run the analysis

Run these commands from the project root. R writes the group and silhouette tables. Export the two PCoA plots manually in RStudio as described in `WORKFLOW.md`.

```bash
bash scripts/prepare_data.sh
mafft --auto results/all_sequences.fasta > results/all_aligned.fasta
Rscript scripts/cluster_sequences.R
python3 scripts/predict_orfs.py
```

Run BLASTP in the NCBI web interface, then prepare the four reference proteins per group and the outgroup. The selected accessions are in `results/reference_selection.csv`; the saved protein sequences are in `results/reference_proteins.faa`. Details are in `WORKFLOW.md`.

```bash
python3 scripts/assemble_phylogeny.py
mafft --auto results/phylogeny_sequences.faa > results/phylogeny_aligned.fasta
OUTGROUP=outgroup_P0A8V2_Escherichia_coli Rscript scripts/phylogeny.R
```

## Methods and rationale

1. **Align before calculating distances.** MAFFT places homologous positions together, so base differences can be compared consistently. JC69 pairwise distances and PCoA in R follow the course practical and show the main distance patterns in two dimensions.
2. **Compare cluster numbers with silhouette scores.** K-means is required by the assignment. It is run on ten PCoA coordinates, using `nstart=25` and `set.seed(123)`. Mean silhouette widths are compared for `k=2` to `k=10`. The sequence with the highest silhouette width in each group is used as its representative; this selects an observed sequence rather than creating an artificial consensus.
3. **Translate candidate protein fragments simply.** The Python script follows the class Biopython example and checks the three forward reading frames, selecting the longest stop-free translated segment. It does not check the reverse strand or confirm complete gene boundaries, so the products are treated as candidate protein fragments.
4. **Use BLASTP and a small reference set for taxonomic context.** BLASTP matches help identify similar proteins. Four annotated RpoB references are included for each group, with *Escherichia coli* K-12 RpoB as a distant bacterial outgroup. A single conserved gene is not sufficient for pathogen confirmation.
5. **Build and root a distance tree.** MAFFT aligns the proteins; R `ape` calculates amino-acid p-distances and a neighbor-joining tree. The outgroup roots the tree. Fifty site-bootstrap replicates show how consistently branches recur under resampling; they do not establish causation.

## Main results

- The best tested mean silhouette score was at `k=5` (0.817); `k=9` was second (0.713). The five groups contained 17, 17, 22, 22 and 22 sequences.
- PCoA axes 1 and 2 explained 64.2% and 13.7% of positive eigenvalue variation.
- The five representative proteins matched DNA-directed RNA polymerase subunit beta (RpoB). The Group 2 representative had a 99.83% identity named match to *Staphylococcus aureus*, with 100% query cover and a displayed E-value of 0.0.
- Group 2 occurred only in `outlet_01` (9 sequences) and `outlet_02` (8 sequences). These fictional outlets are candidates for follow-up in the simulation; the analysis does not prove that the organism caused illness or that either outlet was the source.
- BLASTP and the reference tree do not give identical genus-level suggestions for every group, so taxonomic claims are kept cautious.

## Manual steps for reproduction

1. **Run BLASTP.** Open NCBI Protein BLAST. Paste the five sequences from `results/representative_proteins.faa`, select BLASTP and ClusteredNR, and run the search. For each query, inspect the description, identity, query cover and E-value. Record the best named match in `results/current_blastp_summary.csv`. Database results may change over time.
2. **Prepare references.** Use `results/reference_selection.csv` to look up the UniProt accessions for the four reference proteins per group and outgroup accession P0A8V2. Export each entry as FASTA and combine them in `results/reference_proteins.faa`, retaining accessions and organism names in the headers. Then run the assembly, MAFFT and tree commands above.
3. **Export PCoA figures in RStudio.** Set the working directory to the project root and run `source("scripts/cluster_sequences.R")` in the Console. Enter `p1` to show the outlet plot, then select **Export → Save as Image** and save it as `results/pcoa_by_outlet.png`. Enter `p2` and export it as `results/pcoa_by_group.png`.

## GitHub repository

[charlie03149-hue/Mystery-Meat-Report-](https://github.com/charlie03149-hue/Mystery-Meat-Report-) (private repository). The README, workflow guide, scripts and analysis results are archived here. The report is intentionally excluded until the author approves it.
