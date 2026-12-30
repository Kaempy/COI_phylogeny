NJ phylogenetic tree from sequences

# Preparation

# In this exercise we will construct a phylogenetic tree for the three subspecies of the genus *Homo* during the Pleistocene and the two closest relatives of modern humans, the chimpanzee and the bonobo. We will use the sequences of the 5 species for the well-known mammalian barcode, **cytochrome C oxidase I (COI)** as well as the wild boar, as an outgroup. These 6 sequences were downloaded in FASTA format and saved in the working directory of the exercise. All sequences were then concatenated into the all.fasta file. This concatenation can be done with a text editor or simply with the cat command in the terminal.

# We check the working directory with getwd(). All downloaded files must be in this directory.
getwd()

# Then we load the following libraries: 
library(ape)
library(msa)
library(seqinr)

# Alignment. We read the "all.fasta.txt" file with the 6 sequences and define the "dna" object.
dna<-readDNAStringSet("all.fasta.txt")
dna

# We perform am multiple sequence alignment using "msa" using the "Muscle" algorithm
dna1<-msa(dna, method = "Muscle")
dna1

# Distances between sequences. Fist we turn the dna1 object into an object of class "alignment" and then we estimate distances using the "identity" method.
align <- msaConvert(dna1, type="seqinr::alignment")
d <- dist.alignment(align, "identity")
d

# Unrooted NJ tree
tree <- nj(d)
tree
plot(tree, main="Phylogenetic Tree of Hominids")

# We may save the tree in a Newick form to work with tree depiction tools. 
write.tree(tree, "tree1.txt")
x<-write.tree(tree)
x

# However, our tree is not correct. We need to "root" it with th eoutgroup, which in this case is the wild boar. 

rtree<-root(tree, "Sus_scrofa")
plot(rtree, main="Phylogenetic Tree of Hominids")



