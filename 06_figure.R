# Iteration 6: final tree figure
# Run from the COI_phylogeny folder:  Rscript 06_figure.R

suppressPackageStartupMessages(library(ape))

out   <- "results"
tree  <- read.tree(file.path(out, "04_nj_bootstrap.nwk"))
ml5   <- read.tree(file.path(out, "05_ml_without_boar.nwk"))

# Put the root halfway along the wild boar branch
at_root <- which(tree$edge[, 1] == Ntip(tree) + 1)
tree$edge.length[at_root] <- sum(tree$edge.length[at_root]) / 2

# Put the wild boar at the bottom
tree <- rotateConstr(tree, c("Sus_scrofa", "Pan_troglodytes", "Pan_paniscus",
                             "Homo_denisovan", "Homo_neanderthalensis", "Homo_sapiens"))

# Support for each group: NJ bootstrap / ML bootstrap (without the wild boar)
members <- function(t, node) sort(extract.clade(t, node)$tip.label)
ml_support <- function(tips) {
  for (n in Ntip(ml5) + seq_len(Nnode(ml5)))
    if (identical(members(ml5, n), tips)) return(ml5$node.label[n - Ntip(ml5)])
  NA
}
nodes  <- Ntip(tree) + seq_len(Nnode(tree))
labels <- sapply(nodes, function(n) {
  tips <- members(tree, n)
  if (length(tips) > 3) return("")          # root and all-hominid node
  paste(round(as.numeric(tree$node.label[n - Ntip(tree)])),
        round(as.numeric(ml_support(tips))), sep = " / ")
})
cat("Node labels:", labels[labels != ""], sep = "\n")

names_shown <- c(
  Homo_sapiens          = "italic('Homo sapiens')~'(modern human)'",
  Homo_neanderthalensis = "italic('Homo neanderthalensis')~'(Neanderthal)'",
  Homo_denisovan        = "italic('Homo')~'sp. (Denisovan)'",
  Pan_paniscus          = "italic('Pan paniscus')~'(bonobo)'",
  Pan_troglodytes       = "italic('Pan troglodytes')~'(chimpanzee)'",
  Sus_scrofa            = "italic('Sus scrofa')~'(wild boar, outgroup)'"
)
tip_col <- ifelse(tree$tip.label == "Sus_scrofa", "grey45", "black")
tip_txt <- parse(text = names_shown[tree$tip.label])

draw <- function() {
  par(mar = c(3.2, 1, 3.2, 1), xpd = NA)
  plot(tree, show.tip.label = FALSE, edge.width = 2, x.lim = c(0, 0.26),
       edge.color = ifelse(tree$edge[, 2] == which(tree$tip.label == "Sus_scrofa"),
                           "grey60", "black"))
  pos <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  tips <- seq_len(Ntip(tree))
  text(pos$xx[tips] + 0.003, pos$yy[tips], tip_txt, adj = 0, col = tip_col)
  text(pos$xx[nodes] - 0.002, pos$yy[nodes] + 0.17, labels, adj = 1, cex = 0.8,
       col = "#1F5FA8")
  segments(0, 0.35, 0.02, 0.35, lwd = 2)     # scale bar
  text(0.023, 0.35, "0.02 substitutions per site", adj = 0, cex = 0.8)
  title("COI phylogeny of five hominids, rooted on the wild boar", line = 1.6)
  mtext("Neighbour joining, TN93 distance, 1,542 sites. Bootstrap support (%): NJ / ML without the boar",
        line = 0.4, cex = 0.85)
}
png(file.path(out, "06_final_tree.png"), width = 2700, height = 1500, res = 300)
draw(); invisible(dev.off())
pdf(file.path(out, "06_final_tree.pdf"), width = 9, height = 5)
draw(); invisible(dev.off())

# Second figure: the ML tree with the wild boar, where the root is misplaced.
# Branching order only, because the wild boar branch is too long to draw to scale.
ml <- read.tree(file.path(out, "05_trees.nwk"))[["ML"]]
ml <- rotateConstr(ml, c("Sus_scrofa", "Homo_denisovan", "Pan_troglodytes",
                         "Pan_paniscus", "Homo_neanderthalensis", "Homo_sapiens"))
ml_nodes <- Ntip(ml) + seq_len(Nnode(ml))
ml_text  <- sapply(ml_nodes, function(n) {
  if (length(members(ml, n)) > 4) return("")   # root and all-hominid node
  floor(as.numeric(ml$node.label[n - Ntip(ml)]) + 0.5)
})
cat("ML node labels:", ml_text[ml_text != ""], "\n")

png(file.path(out, "06_ml_tree.png"), width = 2700, height = 1200, res = 300)
par(mar = c(0.5, 1, 2, 1), xpd = NA)
is_boar <- ml$tip.label == "Sus_scrofa"
plot(ml, use.edge.length = FALSE, node.depth = 2, show.tip.label = FALSE,
     edge.width = 2, x.lim = c(0, 7),
     edge.color = ifelse(ml$edge[, 2] == which(is_boar), "grey60", "black"))
pos  <- get("last_plot.phylo", envir = .PlotPhyloEnv)
tips <- seq_len(Ntip(ml))
text(pos$xx[tips] + 0.08, pos$yy[tips], parse(text = names_shown[ml$tip.label]),
     adj = 0, col = ifelse(is_boar, "grey45", "black"))
text(pos$xx[ml_nodes] - 0.05, pos$yy[ml_nodes] + 0.2, ml_text, adj = 1, cex = 0.8,
     col = "#1F5FA8")
title("Maximum likelihood tree with the wild boar", line = 0.6)
invisible(dev.off())
