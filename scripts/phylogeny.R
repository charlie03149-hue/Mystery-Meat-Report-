suppressPackageStartupMessages(library(ape))

script_arg <- grep('--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
project_root <- normalizePath(file.path(dirname(sub('--file=', '', script_arg[1])), '..'))
alignment_file <- file.path(project_root, 'results/phylogeny_aligned.fasta')
outgroup <- Sys.getenv('OUTGROUP')

# Read the aligned proteins and calculate simple p-distances:
# the proportion of aligned amino-acid sites that differ.
aa <- do.call(rbind, read.FASTA(alignment_file, type = 'AA'))
protein_distance <- function(x) {
  dist.aa(x, pairwise.deletion = TRUE, scaled = TRUE)
}
make_nj_tree <- function(x) {
  nj(protein_distance(x))
}

tree <- make_nj_tree(aa)
if (!nzchar(outgroup)) stop('Set OUTGROUP to the exact FASTA tip identifier')
tree <- root(tree, outgroup = outgroup, resolve.root = TRUE)
tree$edge.length <- pmax(0, tree$edge.length)

# Bootstrap resampling repeats the tree calculation on resampled alignment sites.
support <- boot.phylo(tree, aa, make_nj_tree, B = 50, quiet = TRUE, rooted = TRUE)
tree$node.label <- as.character(round(100 * support / 50))
write.csv(data.frame(node = seq_along(support),
                     support_percent = round(100 * support / 50, 1)),
          file.path(project_root, 'results/phylogeny_bootstrap_support.csv'),
          row.names = FALSE)

png(file.path(project_root, 'results/rooted_phylogeny.png'),
    width = 2600, height = 1900, res = 220)
plot(tree, show.node.label = FALSE, cex = .62,
     main = 'Rooted RpoB neighbor-joining tree (p-distance; 50 bootstraps)')
add.scale.bar()
keep <- which(!is.na(support) & support / 50 >= .7)
if (length(keep)) {
  nodelabels(text = round(100 * support[keep] / 50),
             node = Ntip(tree) + keep, cex = .48,
             adj = c(1.25, .5), frame = 'none')
}
dev.off()
write.tree(tree, file.path(project_root, 'results/rooted_phylogeny.nwk'))
