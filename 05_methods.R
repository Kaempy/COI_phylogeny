# Iteration 5: other tree-building methods
# Run from the COI_phylogeny folder:  Rscript 05_methods.R   (about 2 minutes)

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

out   <- "results"
quiet <- pml.control(trace = 0)
aln   <- read.dna(file.path(out, "02_alignment_clean.fasta"), format = "fasta")
dat   <- phyDat(aln)
d     <- dist.dna(aln, model = "TN93")

root_boar <- function(t) root(t, "Sus_scrofa", resolve.root = TRUE)
show_tree <- function(t) { t$edge.length <- NULL; t$node.label <- NULL; write.tree(t) }
show_support <- function(t) {
  clades <- prop.part(t)
  for (i in seq_along(clades))
    if (!is.na(t$node.label[i]) && length(clades[[i]]) < Ntip(t))
      cat(sprintf("%6s  %s\n", t$node.label[i],
                  paste(attr(clades, "labels")[clades[[i]]], collapse = ", ")))
}

# With six species there are only 105 possible unrooted trees, so parsimony and
# likelihood can score every one of them. No search can miss the best tree.
all_trees <- allTrees(6, tip.label = names(dat))
cat("Possible unrooted trees:", length(all_trees), "\n")

# 1. Distance methods
nj_tree    <- root_boar(nj(d))
upgma_tree <- upgma(d)                      # places its own root, assumes a clock

# 2. Maximum parsimony
steps   <- sapply(all_trees, parsimony, data = dat)
mp_tree <- root_boar(all_trees[[which.min(steps)]])
cat("\nMaximum parsimony, three shortest trees (steps):", sort(steps)[1:3], "\n")

# 3. Maximum likelihood: choose the model by BIC
mt <- modelTest(dat, tree = nj(d), model = c("JC", "K80", "HKY", "TrN", "GTR"),
                G = TRUE, I = TRUE, control = quiet)
mt <- mt[order(mt$BIC), ]
cat("\nBest models by BIC:\n")
print(head(mt[, c("Model", "df", "logLik", "AICc", "BIC")], 5), row.names = FALSE)
write.csv(mt, file.path(out, "05_model_test.csv"), row.names = FALSE)
stopifnot(mt$Model[1] == "HKY+I")           # the model used below

# Fit HKY+I to one tree: branch lengths, rate matrix and invariant sites
fit_hky_i <- function(tree, data, bf) {
  tree$edge.length <- rep(0.05, nrow(tree$edge))
  optim.pml(pml(tree, data, bf = bf, inv = 0.5, Q = c(1, 20, 1, 1, 20, 1)),
            model = "HKY", optEdge = TRUE, optQ = TRUE, optInv = TRUE,
            rearrangement = "none", control = quiet)
}
fits   <- lapply(all_trees, fit_hky_i, data = dat, bf = base.freq(aln))
lnl    <- sapply(fits, logLik)
ranked <- order(lnl, decreasing = TRUE)
nj_id  <- which(sapply(all_trees, RF.dist, tree2 = unroot(nj_tree)) == 0)

ml <- fits[[ranked[1]]]
set.seed(2026)
bs <- bootstrap.pml(ml, bs = 1000, optNni = TRUE, multicore = FALSE, control = quiet)
ml_tree <- root_boar(ml$tree)
ml_tree$node.label <- prop.clades(ml_tree, bs, rooted = FALSE) / 10

cat("\nBest ML tree:", show_tree(ml_tree), "\n")
cat("Bootstrap support (%):\n")
show_support(ml_tree)
cat("Wild boar branch (changes per site):", round(max(ml$tree$edge.length), 2), "\n")

# 4. Do the methods agree? 0 = identical branching order
trees <- list(NJ = nj_tree, UPGMA = upgma_tree, MP = mp_tree, ML = ml_tree)
class(trees) <- "multiPhylo"
cat("\nTopological difference between methods (rooted trees):\n")
print(as.matrix(RF.dist(trees, rooted = TRUE)))
write.tree(trees, file.path(out, "05_trees.nwk"), tree.names = TRUE)

# 5. ML puts the root in a different place. Is that difference meaningful?
#    Shimodaira-Hasegawa test: best ML tree against the NJ/UPGMA/MP tree
set.seed(2026)
cat("\nSH test, 1 = best ML tree, 2 = NJ/UPGMA/MP tree (p > 0.05: not worse):\n")
print(SH.test(fits[[ranked[1]]], fits[[nj_id]], B = 10000))

# 6. Repeat ML without the wild boar, to see the grouping free of its long branch
no_boar <- aln[rownames(aln) != "Sus_scrofa", ]
dat5    <- phyDat(no_boar)
fits5   <- lapply(allTrees(5, tip.label = names(dat5)), fit_hky_i,
                  data = dat5, bf = base.freq(no_boar))
ml5     <- fits5[[which.max(sapply(fits5, logLik))]]
set.seed(2026)
bs5 <- bootstrap.pml(ml5, bs = 1000, optNni = TRUE, multicore = FALSE, control = quiet)
ml5_tree <- midpoint(ml5$tree)              # root halfway along the longest path
ml5_tree$node.label <- prop.clades(ml5_tree, bs5, rooted = FALSE) / 10
cat("\nML without the wild boar, midpoint root:", show_tree(ml5_tree), "\n")
cat("Bootstrap support (%):\n")
show_support(ml5_tree)
cat("Same grouping as the NJ tree:",
    RF.dist(ml5_tree, drop.tip(nj_tree, "Sus_scrofa"), rooted = TRUE) == 0, "\n")
write.tree(ml5_tree, file.path(out, "05_ml_without_boar.nwk"))
