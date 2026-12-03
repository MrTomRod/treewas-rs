# usage: Rscript gen_tree.R <n> <seed> <outdir>   -> tree.nwk, edges.tsv (parent child length), tips.txt
suppressPackageStartupMessages(library(ape))
a <- commandArgs(TRUE); n <- as.integer(a[1]); set.seed(as.integer(a[2])); d <- a[3]
dir.create(d, recursive = TRUE, showWarnings = FALSE)
tr <- rcoal(n, tip.label = paste0("t", seq_len(n)))     # Kingman coalescent, ultrametric, rooted binary
tr <- reorder(tr, "cladewise")
write.tree(tr, file.path(d, "tree.nwk"))
write.table(data.frame(parent = tr$edge[, 1], child = tr$edge[, 2], len = tr$edge.length),
            file.path(d, "edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(tr$tip.label, file.path(d, "tips.txt"))
