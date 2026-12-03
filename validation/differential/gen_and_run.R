# Randomised differential test: generate random datasets, run R treeWAS, dump results.
# Maintained from the independent review harness (scratch/review/diff); driven by validation/differential_test.sh.
# Usage: Rscript gen_and_run.R <outdir> <first_case> <last_case> [profile]
#   (environment DIFF_TAG = "upstream" | "reference": the results go to r_<tag>.json; inputs are deterministic
#    given the case number and profile, so both images see the same files)
# profile: "binary"/"binaryL" (rooted binary trees, binary phen, options varied), "unrooted" (midpoint-rooted),
#          "multi" (multifurcating trees), "cont" (continuous phen), "cat" (3-level categorical phen),
#          "mixed" (all of the above)
suppressPackageStartupMessages({library(ape); library(treeWAS); library(jsonlite)})
args <- commandArgs(TRUE)
outdir <- args[1]; first <- as.integer(args[2]); last <- as.integer(args[3])
profile <- if (length(args) >= 4) args[4] else "binary"
tag <- Sys.getenv("DIFF_TAG", "upstream")

dumpj <- function(x, f) writeLines(toJSON(x, auto_unbox = TRUE, digits = NA, na = "string", null = "null"), f)

for (case in first:last) {
  set.seed(100000 + case + switch(profile, mixed = 50000, binaryL = 70000, cat = 80000, unrooted = 90000, cont = 95000, multi = 110000, 0))
  d <- file.path(outdir, sprintf("case%03d", case)); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  n <- sample(c(4, 5, 6, 8, 10, 15, 20, 30, 40, 60), 1)
  if (profile == "cat") n <- sample(c(15, 20, 30, 40, 60), 1)
  rooted <- TRUE
  if (profile == "mixed" && runif(1) < 0.3) rooted <- FALSE
  if (profile == "unrooted") rooted <- FALSE
  tree <- rtree(n, rooted = rooted)
  if (runif(1) < 0.15) tree$edge.length[sample(length(tree$edge.length), 1)] <- 0  # zero-length edge
  if (profile == "multi") {                                                          # polytomies
    ie <- which(tree$edge[, 2] > n & tree$edge[, 1] != n + 1)
    if (length(ie) > 0) tree$edge.length[sample(ie, min(length(ie), sample(1:3, 1)))] <- 0
    tree <- di2multi(tree, tol = 1e-12)
  }
  tips <- tree$tip.label
  # phenotype
  ptype <- "binary01"
  if (profile == "cat") ptype <- "categorical"
  if (profile == "cont") ptype <- "continuous"
  if (profile == "mixed") ptype <- sample(c("binary01", "binaryAB", "continuous", "categorical", "binary12"), 1)
  repeat {
    ph <- switch(ptype,
      binary01 = sample(0:1, n, TRUE),
      binary12 = sample(1:2, n, TRUE),
      binaryAB = sample(c("A", "B"), n, TRUE),
      continuous = round(rnorm(n), 3),
      categorical = sample(c("red", "green", "blue"), n, TRUE))
    if (length(unique(ph)) >= 2 && (ptype != "categorical" || length(unique(ph)) == 3)) break
  }
  names(ph) <- tips
  phnum <- if (is.numeric(ph)) as.numeric(ph) else as.numeric(as.factor(ph))
  phb <- as.numeric(phnum > median(phnum)); if (length(unique(phb)) < 2) phb <- as.numeric(phnum == max(phnum))
  # loci
  L <- sample(c(1, 2, 3, 5, 20, 50, 120), 1, prob = c(1, 1, 1, 1, 3, 3, 3))
  if (profile %in% c("binaryL", "cat", "unrooted", "cont")) L <- sample(c(10, 30, 80, 200), 1)
  snps <- matrix(0, n, L, dimnames = list(tips, if (profile == "cat") as.character(1:L) else sprintf("L%03d", 1:L)))
  for (j in 1:L) {
    kind <- sample(c("rand", "assoc", "const"), 1, prob = if (profile == "cat") c(0.7, 0.3, 0) else c(0.7, 0.25, 0.05))
    p <- runif(1, 0.1, 0.6)
    col <- switch(kind, rand = rbinom(n, 1, p),
                  assoc = { x <- phb; flip <- runif(n) < runif(1, 0, 0.25); x[flip] <- 1 - x[flip]; x },
                  const = rep(sample(0:1, 1), n))
    if (kind != "const" && length(unique(col)) < 2) col[sample(n, 1)] <- 1 - col[1]
    snps[, j] <- col
  }
  if (all(snps == snps[1, 1])) snps[1, 1] <- 1 - snps[1, 1]
  # duplicated locus sometimes
  if (L >= 3 && runif(1) < 0.3) snps[, L] <- snps[, 1]
  hasNA <- runif(1) < 0.5 && profile != "cat"
  if (hasNA) {
    rate <- runif(1, 0.02, 0.2)
    snps[matrix(runif(n * L) < rate, n, L)] <- NA
    if (runif(1) < 0.3 && n > 5) snps[sample(n, 1), ] <- NA     # all-NA individual
  }
  phenNA <- runif(1) < 0.2 && n > 5 && profile != "cat"
  if (phenNA) ph[sample(n, 1)] <- NA
  # options
  opt <- list(test = c("terminal", "simultaneous", "subsequent"), correct.prop = FALSE,
              p.value = 0.01, p.value.correct = "bonf", p.value.by = "count", n.snps.sim = NULL,
              phen.type = NULL)
  r <- runif(1)
  if (r < 0.10) opt$test <- "terminal" else if (r < 0.18) opt$test <- "subsequent" else if (r < 0.24) opt$test <- c("simultaneous", "terminal")
  if (runif(1) < 0.2) opt$correct.prop <- TRUE
  if (runif(1) < 0.15) opt$p.value.by <- "density"
  r <- runif(1); if (r < 0.15) opt$p.value.correct <- "fdr" else if (r < 0.25) opt$p.value.correct <- "none"
  if (runif(1) < 0.2) opt$p.value <- 0.05
  if (runif(1) < 0.2) opt$n.snps.sim <- sample(c(37, 200, 3 * L, L), 1)
  if (ptype == "categorical") opt$phen.type <- "categorical"
  # write files, shuffled orders
  write.tree(tree, file.path(d, "tree.nwk"))
  ro <- sample(n); po <- sample(n)
  sm <- snps[ro, , drop = FALSE]
  out <- cbind(id = rownames(sm), apply(sm, 2, function(v) ifelse(is.na(v), "NA", as.character(v))))
  if (L == 1) out <- matrix(out, ncol = 2, dimnames = list(NULL, c("id", colnames(snps))))
  write.table(out, file.path(d, "snps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(id = names(ph)[po], phen = ifelse(is.na(ph[po]), "NA", as.character(ph[po]))),
              file.path(d, "phen.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  dumpj(list(n = n, L = L, ptype = ptype, rooted = rooted, binary = is.binary(tree) && is.rooted(tree) || !is.rooted(tree) && is.binary(tree), profile = profile, hasNA = hasNA, phenNA = phenNA,
             test = opt$test, correct_prop = opt$correct.prop, p_value = opt$p.value,
             p_value_correct = opt$p.value.correct, p_value_by = opt$p.value.by,
             n_snps_sim = opt$n.snps.sim, phen_type = opt$phen.type), file.path(d, "case.json"))
  # read back exactly as the Rust CLI would
  tr <- read.tree(file.path(d, "tree.nwk"))
  S <- read.table(file.path(d, "snps.tsv"), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                  colClasses = c("character", rep("numeric", L)), na.strings = "NA")
  S <- as.matrix(S)
  P <- read.table(file.path(d, "phen.tsv"), header = TRUE, sep = "\t", colClasses = "character", na.strings = "NA")
  pv <- P$phen; if (Hmisc::all.is.numeric(pv[!is.na(pv)])) pv <- as.numeric(pv); names(pv) <- P$id
  pvc <- if (identical(opt$p.value.correct, "none")) FALSE else opt$p.value.correct
  callargs <- list(snps = S, phen = pv, tree = tr, seed = 1, test = opt$test, correct.prop = opt$correct.prop,
                   p.value = opt$p.value, p.value.correct = pvc, p.value.by = opt$p.value.by,
                   plot.tree = FALSE, plot.manhattan = FALSE, plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)
  if (!is.null(opt$n.snps.sim)) callargs$n.snps.sim <- opt$n.snps.sim
  if (!is.null(opt$phen.type)) callargs$phen.type <- opt$phen.type
  set.seed(2024)
  res <- tryCatch({
    warns <- character()
    out <- withCallingHandlers(capture.output(rr <- do.call(treeWAS, callargs)),
                               warning = function(w) {warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")})
    list(ok = TRUE, r = rr, warns = warns)
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
  if (!res$ok) { dumpj(list(error = res$msg), file.path(d, paste0("r_", tag, ".json"))); cat(case, "R ERROR:", res$msg, "\n"); next }
  rr <- res$r
  tests <- list()
  for (t in opt$test) {
    x <- rr[[t]]
    sigtab <- x$sig.snps
    tests[[t]] <- list(threshold = unname(x$sig.thresh), corr_dat = unname(x$corr.dat),
                       names = names(x$corr.dat), p_vals = unname(x$p.vals), corr_sim = unname(x$corr.sim),
                       sig = if (is.data.frame(sigtab)) rownames(sigtab) else character(),
                       sig_table = if (is.data.frame(sigtab)) as.list(sigtab) else NULL)
  }
  pw <- NULL
  if (!is.null(rr$pairwise)) pw <- names(rr$pairwise$pairwise.combined)
  dumpj(list(tests = tests, combined = rr$treeWAS.combined$treeWAS.combined,
             n_subs = unname(rr$dat$n.subs), n_sim = ncol(rr$dat$snps.sim), warnings = res$warns,
             loci = colnames(rr$dat$snps), tips = rr$dat$tree$tip.label, pairwise = pw), file.path(d, paste0("r_", tag, ".json")))
  cat(case, "ok n=", n, "L=", L, ptype, "\n")
}
