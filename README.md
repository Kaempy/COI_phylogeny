# Phylogenetic tree from COI gene sequences

R scripts for building a phylogenetic tree of six species from the mitochondrial COI gene, rooted on the wild boar (*Sus scrofa*). Coursework for Computational Biology (QE2), Democritus University of Thrace.

![Phylogenetic tree](results/06_final_tree.png)

Neighbour-joining tree with TN93 distances. The numbers are bootstrap support (%) from neighbour joining and from maximum likelihood without the wild boar.

## Files

| File | Purpose |
|---|---|
| `00_original.R` | Pipeline provided in the course, unchanged |
| `01_baseline.R` | The same method as a script that saves its outputs |
| `02_fixes.R` | Alignment, quality checks and corrected rooting |
| `03_distances.R` | Comparison of p-distance, JC69, K80 and TN93 |
| `04_bootstrap.R` | Neighbour-joining tree with 1,000 bootstrap replicates |
| `05_methods.R` | UPGMA, maximum parsimony and maximum likelihood |
| `06_figure.R` | Final tree and ML tree figures |
| `data/` | COI sequences of the six species, provided in the course |
| `results/` | Output of each script, with matching numbers |

## How to run

Install the packages once, in R:

```r
install.packages(c("ape", "seqinr", "phangorn", "BiocManager"))
BiocManager::install("msa")
```

Then run the scripts in order from the main folder:

```bash
Rscript 02_fixes.R
Rscript 03_distances.R
Rscript 04_bootstrap.R
Rscript 05_methods.R    # about 2 minutes
Rscript 06_figure.R
```

`01_baseline.R` is optional and can be run on its own.
