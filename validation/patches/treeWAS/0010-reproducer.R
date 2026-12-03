suppressMessages({library(ape); library(treeWAS)})
d <- "validation/datasets/small_binary"
tr <- read.tree(file.path(d,"tree.nwk"))
S <- as.matrix(read.delim(file.path(d,"snps.tsv"), row.names=1, check.names=FALSE))
P <- read.delim(file.path(d,"phen.tsv")); phen <- setNames(P$phen, P$id)
j <- which(colnames(S)=="L0001")
for (SR in c("parsimony","ML")) for (cols in list(j, 5:6)) {
 s1 <- S[, cols, drop=FALSE]
 r <- tryCatch({ invisible(capture.output(suppressWarnings(o <- treeWAS(s1, phen, tr, seed=1, snps.reconstruction=SR, snps.sim.reconstruction=SR, n.snps.sim = 10*ncol(s1), plot.tree=FALSE, plot.manhattan=FALSE, plot.null.dist=FALSE, plot.null.dist.pairs=FALSE)))); paste("ok", length(o$terminal$corr.sim), signif(o$terminal$sig.thresh,4)) },
   error=function(e) paste("Error:", conditionMessage(e)))
 cat(ncol(s1), "locus/loci:", r, "\n")
}
