# Iteration 4: bootstrap support for the NJ tree
# Run from the COI_phylogeny folder:  Rscript 04_bootstrap.R

suppressPackageStartupMessages(library(ape))

out <- "results"
aln <- read.dna(file.path(out, "02_alignment_clean.fasta"), format = "fasta")

make_tree <- function(x) nj(dist.dna(x, model = "TN93"))
tree <- make_tree(aln)

# Resample the alignment columns 1,000 times and rebuild the tree each time
set.seed(2026)
reps <- boot.phylo(tree, aln, make_tree, B = 1000, trees = TRUE, quiet = TRUE)$trees

# Root first, then count, so each value sits on the correct branch
rtree <- root(tree, "Sus_scrofa", resolve.root = TRUE)
support <- prop.clades(rtree, reps, rooted = FALSE) / 10
rtree$node.label <- support

cat("Bootstrap support (%), 1,000 replicates:\n")
clades <- prop.part(rtree)
for (i in seq_along(clades))
  cat(sprintf("%6s  %s\n", support[i],
              paste(attr(clades, "labels")[clades[[i]]], collapse = ", ")))
write.tree(rtree, file.path(out, "04_nj_bootstrap.nwk"))
