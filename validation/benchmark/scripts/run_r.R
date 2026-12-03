# usage: Rscript run_r.R <datadir> <outdir> [mem.lim GB]   (upstream R treeWAS, seed=1, default 10x simulated loci)
suppressPackageStartupMessages({library(ape); library(treeWAS)})
a <- commandArgs(TRUE); d <- a[1]; o <- a[2]; memlim <- if (length(a) >= 3 && nzchar(a[3])) as.numeric(a[3]) else NULL
chunk <- if (length(a) >= 4 && nzchar(a[4])) as.integer(a[4]) else NULL
dir.create(o, recursive = TRUE, showWarnings = FALSE)
t_read <- system.time({
  tree <- read.tree(file.path(d, "tree.nwk"))
  sf <- if (file.exists(file.path(d, "snps.tsv.gz"))) file.path(d, "snps.tsv.gz") else file.path(d, "snps.tsv")
  hdr <- strsplit(readLines(gzfile(sf), n = 1), "\t")[[1]]
  if (Sys.getenv("READER") == "fread") {   # lower-memory reader (data.table::fread), used only where read.table + as.matrix exhausts memory
    s <- data.table::fread(cmd = paste("zcat", sf), sep = "\t", header = TRUE, na.strings = "NA", colClasses = list(character = 1L), data.table = FALSE)
    rn <- s[[1]]; s <- s[, -1, drop = FALSE]; snps <- as.matrix(s); rm(s); rownames(snps) <- rn; storage.mode(snps) <- "double"
  } else {
    s <- read.table(sf, header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE, na.strings = "NA",
                    colClasses = c("character", rep("numeric", length(hdr) - 1)), row.names = 1)
    snps <- as.matrix(s); rm(s)
  }
  p <- read.delim(file.path(d, "phen.tsv"), stringsAsFactors = FALSE, na.strings = "NA", colClasses = c(id = "character"))
  phen <- setNames(p$phen, p$id)
})
cat(sprintf("BENCH read_s %.2f\nBENCH dims %d x %d\n", t_read[["elapsed"]], nrow(snps), ncol(snps)))
args <- list(snps = snps, phen = phen, tree = tree, seed = 1, plot.tree = FALSE, plot.manhattan = FALSE, plot.null.dist = FALSE)
if (!is.null(memlim)) args$mem.lim <- memlim
if (!is.null(chunk)) args$chunk.size <- chunk
t_tw <- system.time(res <- do.call(treeWAS, args))
cat(sprintf("BENCH treeWAS_elapsed_s %.2f\nBENCH treeWAS_user_s %.2f\nBENCH treeWAS_sys_s %.2f\n", t_tw[["elapsed"]], t_tw[["user.self"]], t_tw[["sys.self"]]))
cat(sprintf("BENCH loci_analysed %d\nBENCH sim_loci %d\n", ncol(res$dat$snps), ncol(res$dat$snps.sim)))
rows <- list()
for (t in c("terminal", "simultaneous", "subsequent")) {
  x <- res[[t]]; sg <- if (is.data.frame(x$sig.snps)) rownames(x$sig.snps) else character()
  cat(sprintf("BENCH %s threshold %.6g n_sig %d\n", t, x$sig.thresh, length(sg)))
  rows[[t]] <- data.frame(test = t, threshold = x$sig.thresh, locus = if (length(sg)) sg else NA)
}
write.table(do.call(rbind, rows), file.path(o, "r_sig.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cmb <- res$treeWAS.combined$treeWAS.combined
cat(sprintf("BENCH combined %s\n", paste(cmb, collapse = ",")))
