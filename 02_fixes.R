# Iteration 2: fix the problems found in the original pipeline
# Run from the COI_phylogeny folder:  Rscript 02_fixes.R
# Writes the clean alignment that every later script reads.

suppressPackageStartupMessages({
  library(msa)
  library(ape)
})

out <- "results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# 1. Align with MUSCLE, as in the original
dna <- readDNAStringSet("data/all.fasta.txt")
aln <- as.DNAbin(msaConvert(msa(dna, method = "Muscle"), type = "seqinr::alignment"))
aln <- aln[names(dna), ]                       # back to the input order

# 2. Remove every column that contains a gap
has_gap <- colSums(as.character(aln) == "-") > 0
cat("Alignment columns:", ncol(aln), "\n")
cat("Columns with gaps:", which(has_gap), "\n")
clean <- aln[, !has_gap]
cat("Columns kept:", ncol(clean), "\n")
stopifnot(ncol(clean) %% 3 == 0)               # still whole codons

# 3. Translate with the vertebrate mitochondrial code (code 2).
#    A stop codon before the last position would mean a bad sequence.
aa <- as.character(trans(clean, code = 2))
early_stops <- rowSums(aa[, -ncol(aa)] == "*")
cat("\nStop codons before the end:\n")
print(early_stops)
stopifnot(all(early_stops == 0))

# 4. Where the variation is
bases    <- as.character(clean)
variable <- apply(bases, 2, function(x) length(unique(x)) > 1)
informative <- apply(bases, 2, function(x) sum(table(x) >= 2) >= 2)
cat("\nVariable sites:", sum(variable), "\n")
cat("Parsimony-informative sites:", sum(informative), "\n")
cat("Variable sites by codon position:\n")
print(table(codon_position = (which(variable) - 1) %% 3 + 1))

# 5. p-distance: the plain proportion of sites that differ
p <- dist.dna(clean, model = "raw")
cat("\np-distances:\n")
print(round(p, 4))

# 6. NJ tree with a true two-way root on the wild boar
tree <- root(nj(p), outgroup = "Sus_scrofa", resolve.root = TRUE)
cat("\nis.rooted():", is.rooted(tree), "\n")
stopifnot(is.rooted(tree))

write.dna(clean, file.path(out, "02_alignment_clean.fasta"), format = "fasta",
          nbcol = -1, colsep = "")
write.csv(round(as.matrix(p), 6), file.path(out, "02_p_distances.csv"))
write.tree(tree, file.path(out, "02_tree.nwk"))
