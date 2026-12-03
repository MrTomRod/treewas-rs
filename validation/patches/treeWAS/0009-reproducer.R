suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn", as.character(packageVersion("phangorn")), "\n")
## Categorical phenotype (4 levels = combination of the genotypes at two loci) for which exactly ONE locus is significant
sim <- suppressWarnings(coalescent.sim(n.ind = 60, n.snps = 100, n.subs = 1, n.snps.assoc = 0, plot = FALSE, seed = 11))
snps <- sim$snps; tree <- sim$tree
fr <- colMeans(snps); j <- which(fr > 0.3 & fr < 0.7)[1:2]
phen <- c("A", "B", "C", "D")[1 + snps[, j[1]] + 2 * snps[, j[2]]]; names(phen) <- rownames(snps)
run <- function(snps) tryCatch({
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(snps, phen, tree, phen.type = "categorical", seed = 1, plot.tree = FALSE, plot.manhattan = FALSE,
                   plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  paste0("ok; significant: ", paste(out$treeWAS.combined$treeWAS.combined, collapse = ","),
         "; pairwise results: ", if (is.null(out$pairwise$pairwise.combined)) "none" else paste(names(out$pairwise$pairwise.combined), collapse = " "))
}, error = function(e) paste("Error:", conditionMessage(e)))
s1 <- snps; colnames(s1) <- paste0("L", seq_len(ncol(s1)))
cat("non-numeric locus names:", run(s1), "\n")
s2 <- snps; colnames(s2) <- seq_len(ncol(s2))
cat("numeric locus names 1..100:", run(s2), "\n")
