# Bristol simulated foodborne outbreak sequence analysis

This is a teaching simulation using 100 fictional bacterial DNA sequences from eight fictional outlets. It is not a real outbreak investigation. The analysis found five sequence groups and compared one representative protein per group with database references. A single conserved gene cannot show which organism caused illness or prove an outlet was the source.

## Project files

- `data/sequences_by_outlet/`: supplied FASTA files grouped by outlet.
- `scripts/`: Bash, Python/Biopython and R scripts following interfaces used in the class materials.
- `results/`: sequence groups, silhouette scores, representatives, current BLASTP summary, alignments, figures and tree.
- `report/report.md`: local report draft for author review; it has not been synchronized to GitHub.
- `操作步骤_中文.md`: detailed Chinese run-through.

## Run order

Run commands from this project directory. MAFFT is used for multiple sequence alignment. BLASTP is a manual web step described below.

```bash
bash scripts/prepare_data.sh
mafft --auto results/all_sequences.fasta > results/all_aligned.fasta
Rscript scripts/cluster_sequences.R
python3 scripts/predict_orfs.py
# Run BLASTP on the five sequences in results/representative_proteins.faa
# Then assemble the supplied reference proteins and outgroup:
python3 scripts/assemble_phylogeny.py
mafft --auto results/phylogeny_sequences.faa > results/phylogeny_aligned.fasta
OUTGROUP=outgroup_P0A8V2_Escherichia_coli Rscript scripts/phylogeny.R
```

For BLASTP, open the NCBI Protein BLAST page, paste the five translated sequences, choose the ClusteredNR protein database, run BLASTP, and inspect the named hits, query coverage, identity and E-value. The observed hits for this run are summarized in `results/current_blastp_summary.csv`. Database results may change over time. Reference accessions used in the tree are listed in `results/reference_selection.csv`; the FASTA sequences are in `results/reference_proteins.faa`.

## Main settings and findings

- R calculates JC69 pairwise DNA distances from the alignment and uses `cmdscale` with 10 coordinates for PCoA. The same 10 coordinates are used for k-means and Euclidean distances in silhouette analysis. Candidate k values are 2 to 10; `set.seed(123)` and `nstart=25` are used.
- The highest mean silhouette is k=5 (0.817); k=9 is second (0.713). The five group sizes are 17, 17, 22, 22 and 22. The chosen representative is the group member with the largest silhouette width.
- PCoA1 explains 64.2% and PCoA2 13.7% of positive eigenvalue variation. Figures are `results/pcoa_by_outlet.png` and `results/pcoa_by_group.png`.
- The Python script follows the class translation example and examines three forward reading frames. It keeps the longest stop-free translated fragment as a candidate protein. It does not check the reverse strand or establish that a complete biological ORF was found.
- The five current BLASTP matches are all annotated as DNA-directed RNA polymerase subunit beta (RpoB). The group 2 representative has a 99.83% identity named hit to *Staphylococcus aureus* (100% query cover; displayed E-value 0.0). Group 2 occurs in outlet_01 and outlet_02 only. This is a candidate for follow-up in the simulation, not proof of causation.
- The protein tree was aligned with MAFFT, calculated with R `ape` neighbor joining on amino-acid p-distances, rooted with *Escherichia coli* RpoB, and assessed with 50 bootstrap replicates. See `results/rooted_phylogeny.png` and `.nwk`.

## Software

Bash, Python 3 with Biopython, MAFFT, and R with `ape`, `cluster`, and `ggplot2`. BLASTP is run through the NCBI website.

## GitHub and review status

Project repository: [charlie03149-hue/Mystery-Meat-Report-](https://github.com/charlie03149-hue/Mystery-Meat-Report-) (private). The README, scripts and analysis results are synchronized there. The report is a local draft and is deliberately excluded until the author approves it.
