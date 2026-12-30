# COI phylogeny - baseline
# Same method as 00_original.R. The only changes: it runs as a script, reads
# from data/ and saves its outputs to results/.
# Run from the COI_phylogeny folder:  Rscript 01_baseline.R

suppressPackageStartupMessages({
  library(msa)
  library(ape)
  library(seqinr)
})

out <- "results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# 1. Read the six COI sequences
dna <- readDNAStringSet("data/all.fasta.txt")

# 2. Align with MUSCLE
aln <- msaConvert(msa(dna, method = "Muscle"), type = "seqinr::alignment")

# 3. "Identity" distance. seqinr returns sqrt(1 - identity), not 1 - identity
d <- dist.alignment(aln, "identity")
write.csv(round(as.matrix(d), 6), file.path(out, "01_distances.csv"))

# 4. Neighbour-joining tree, then root on the wild boar
tree  <- nj(d)
rtree <- root(tree, "Sus_scrofa")

# 5. Save
write.tree(rtree, file.path(out, "01_tree.nwk"))
png(file.path(out, "01_tree.png"), width = 1800, height = 1200, res = 200)
plot(rtree, main = "Phylogenetic Tree of Hominids")
invisible(dev.off())

cat("Alignment length:", nchar(aln$seq[1]), "\n")
cat("is.rooted():", is.rooted(rtree), "\n")
cat(write.tree(rtree), "\n")
