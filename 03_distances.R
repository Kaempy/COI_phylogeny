# Iteration 3: compare evolutionary distances
# Run from the COI_phylogeny folder:  Rscript 03_distances.R

suppressPackageStartupMessages(library(ape))

out <- "results"
aln <- read.dna(file.path(out, "02_alignment_clean.fasta"), format = "fasta")

# raw  = proportion of differing sites, no correction
# JC69 = corrects for repeated changes, all changes equally likely
# K80  = also separates transitions from transversions
# TN93 = also allows unequal base frequencies and two transition rates
models <- c("raw", "JC69", "K80", "TN93")
dists  <- lapply(setNames(models, models), function(m) dist.dna(aln, model = m))

# 1. The four distances for every pair of species
pairs <- combn(rownames(aln), 2)
tab <- data.frame(
  species_1 = pairs[1, ], species_2 = pairs[2, ],
  sapply(dists, function(d) round(as.matrix(d)[t(pairs)], 4))
)
print(tab)
write.csv(tab, file.path(out, "03_distances.csv"), row.names = FALSE)

# 2. What the models assume, checked against the data
cat("\nBase frequencies:\n")
print(round(base.freq(aln), 3))
ts <- as.matrix(dist.dna(aln, "TS"))[t(pairs)]
tv <- as.matrix(dist.dna(aln, "TV"))[t(pairs)]
cat("\nTransitions and transversions:\n")
print(data.frame(species_1 = pairs[1, ], species_2 = pairs[2, ],
                 transitions = ts, transversions = tv, ratio = round(ts / tv, 1)))

# 3. Does the choice of distance change the tree?
trees <- lapply(dists, function(d) root(nj(d), "Sus_scrofa", resolve.root = TRUE))
class(trees) <- "multiPhylo"
cat("\nTopological difference from the TN93 tree (0 = same):\n")
print(sapply(trees, function(t) dist.topo(unroot(t), unroot(trees$TN93))))
write.tree(trees, file.path(out, "03_trees.nwk"), tree.names = TRUE)
