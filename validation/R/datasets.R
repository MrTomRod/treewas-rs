# Dataset generators for the fixture suite.  Every generator returns
#   list(snps = <numeric 0/1/NA matrix, rows = individuals>, phen = <named vector>,
#        tree = <phylo>, notes = <chr>, extra = <list>)
# and `write_dataset()` writes validation/datasets/<name>/{tree.nwk,snps.tsv,phen.tsv}.
# gen_fixtures.R then READS THESE FILES BACK before running treeWAS, so R sees
# exactly the same inputs (incl. ape's node numbering from read.tree) as the Rust CLI.

suppressMessages({ library(ape); library(treeWAS) })

# ---- shared helpers -------------------------------------------------------
relabel <- function(sim, prefix, shuffle_seed) {
  n <- nrow(sim$snps)
  new <- sprintf("%s%02d", prefix, seq_len(n))
  old <- as.character(sim$tree$tip.label)
  map <- setNames(new, old)
  sim$tree$tip.label <- unname(map[old])
  snps <- sim$snps; rownames(snps) <- unname(map[rownames(snps)])
  phen <- sim$phen; names(phen) <- unname(map[names(phen)])
  # Shuffle the row order of snps and the element order of phen independently of
  # the tree tip order (treeWAS must re-align them).
  set.seed(shuffle_seed)
  snps <- snps[sample(n), , drop = FALSE]
  phen <- phen[sample(n)]
  sim$snps <- snps; sim$phen <- phen
  sim
}

colnames_loci <- function(snps, prefix = "L") {
  colnames(snps) <- sprintf("%s%04d", prefix, seq_len(ncol(snps)))
  snps
}

# Descendant tips of an internal node
tips_below <- function(tree, node) {
  n <- length(tree$tip.label)
  d <- phangorn::Descendants(tree, node, type = "tips")[[1]]
  d[d <= n]
}

# ---- 1. example -----------------------------------------------------------
gen_example <- function() {
  e <- new.env()
  data("snps", package = "treeWAS", envir = e)
  data("phen", package = "treeWAS", envir = e)
  data("tree", package = "treeWAS", envir = e)
  data("snps.assoc", package = "treeWAS", envir = e)
  tree <- e$tree
  tree$node.label <- NULL
  # vignette preprocessing: remove redundant complementary columns (x.a / x.g ...)
  snps_raw <- e$snps
  suff <- unique(keepLastN(colnames(snps_raw), 2))
  stopifnot(all(suff %in% c(".a", ".c", ".g", ".t")))
  snps_bin <- get.binary.snps(snps_raw)
  list(snps = snps_bin, snps_raw = snps_raw, phen = e$phen, tree = tree,
       notes = c("Bundled treeWAS example data (data(snps), data(phen), data(tree)).",
                 "snps.tsv is the vignette-preprocessed matrix: get.binary.snps(snps) (one column per binary locus).",
                 "snps_raw.tsv.gz is the bundled matrix as is (complementary duplicate columns kept)."),
       extra = list(snps_assoc = e$snps.assoc,
                    colnames_kept_by_get_binary_snps = colnames(snps_bin),
                    n_raw_cols = ncol(snps_raw)))
}

# ---- 2. small_binary ------------------------------------------------------
gen_small_binary <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 30, n.snps = 300, n.subs = 1, n.snps.assoc = 5,
                                         assoc.prob = 100, n.phen.subs = 15, plot = FALSE, seed = 11))
  snps <- sim$snps; phen <- sim$phen - 1  # 0/1 numeric
  names(phen) <- names(sim$phen)
  s <- list(snps = snps, phen = phen, tree = sim$tree)
  s$tree$tip.label <- as.character(s$tree$tip.label)
  s <- relabel(s, "s", 101)
  s$snps <- colnames_loci(s$snps)
  s$notes <- c("coalescent.sim(n.ind=30, n.snps=300, n.subs=1, n.snps.assoc=5, assoc.prob=100, n.phen.subs=15, seed=11).",
               "Binary numeric phenotype 0/1; snps rows and phen order shuffled relative to tree tips.")
  s$extra <- list(snps_assoc = sprintf("L%04d", sim$snps.assoc))
  s
}

# ---- 3. small_na ----------------------------------------------------------
gen_small_na <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 32, n.snps = 300, n.subs = 1, n.snps.assoc = 5,
                                         assoc.prob = 100, n.phen.subs = 15, plot = FALSE, seed = 22))
  snps <- sim$snps; phen <- sim$phen
  s <- list(snps = snps, phen = phen, tree = sim$tree)
  s$tree$tip.label <- as.character(s$tree$tip.label)
  s <- relabel(s, "n", 202)
  snps <- colnames_loci(s$snps); phen <- s$phen; tree <- s$tree
  assoc <- sim$snps.assoc
  inds <- rownames(snps); n <- length(inds)
  set.seed(303)
  # (a) individual with entirely missing genotype row; (b) individual with missing phenotype
  ind_allna <- inds[3]; ind_phenna <- inds[7]
  kept <- setdiff(inds, c(ind_allna, ind_phenna))      # 30 individuals remain
  nk <- length(kept); thr <- floor(nk * 3 / 4)         # NA count > thr is removed (thr = 22)
  free <- setdiff(seq_len(ncol(snps)), assoc)
  # (c) ~5% scattered NA over free (non-assoc) loci and also over a few assoc loci (sparsely)
  m <- matrix(FALSE, n, ncol(snps), dimnames = dimnames(snps))
  cells <- which(matrix(TRUE, n, ncol(snps)))
  nna <- round(0.05 * n * ncol(snps))
  m[sample(cells, nna)] <- TRUE
  # (d) special loci (never assoc): all-NA, >75% NA, boundary 75% (kept), boundary+1 (removed)
  sp <- sample(free, 6)
  col_allna <- sp[1]; col_80 <- sp[2:3]; col_edge_keep <- sp[4]; col_edge_drop <- sp[5]; col_85 <- sp[6]
  m[, sp] <- FALSE
  m[, col_allna] <- TRUE
  fill <- function(col, k) { m[, col] <<- FALSE; m[sample(kept, k), col] <<- TRUE }
  fill(col_80[1], 25); fill(col_80[2], 28); fill(col_85, 27)
  fill(col_edge_keep, thr)       # exactly floor(0.75 n) NAs among kept rows -> retained
  fill(col_edge_drop, thr + 1)   # one more -> removed
  snps[m] <- NA
  snps[ind_allna, ] <- NA
  phen[ind_phenna] <- NA
  phen <- phen[names(phen)]
  phen_chr <- c("A", "B")[phen]; names(phen_chr) <- names(phen)   # string binary phenotype
  list(snps = snps, phen = phen_chr, tree = tree,
       notes = c("coalescent.sim(n.ind=32, n.snps=300, n.snps.assoc=5, seed=22), then NA injection (seed 303).",
                 "~5% scattered NAs; one all-NA locus; loci with 25/27/28 NA of 32; boundary loci with exactly 22 (kept) and 23 (removed) NAs among the 30 retained individuals;",
                 "one individual with an all-NA genotype row; one individual with NA phenotype. String phenotype A/B."),
       extra = list(snps_assoc = sprintf("L%04d", sim$snps.assoc),
                    ind_allna_genotype = ind_allna, ind_na_phen = ind_phenna,
                    col_allna = colnames(snps)[col_allna], cols_gt75 = colnames(snps)[c(col_80, col_85)],
                    col_boundary_kept = colnames(snps)[col_edge_keep], col_boundary_removed = colnames(snps)[col_edge_drop],
                    threshold_floor_075n = thr))
}

# ---- 4. unrooted_multi ----------------------------------------------------
# `variant`: "full" = trifurcating root + multifurcation + zero + negative edge
#            fallback variants are produced if midpoint() cannot handle that.
make_unrooted_multi_tree <- function(tree, negative = TRUE, multifurc = TRUE, zero = TRUE, seed = 404) {
  set.seed(seed)
  tr <- unroot(tree)                       # root becomes a trifurcation
  n <- length(tr$tip.label)
  int_edges <- which(tr$edge[, 2] > n)
  if (multifurc) {
    # collapse two internal edges (not touching the root) into multifurcations
    cand <- int_edges[tr$edge[int_edges, 1] != n + 1]
    pick <- sample(cand, 2)
    tr$edge.length[pick] <- 0
    tr <- di2multi(tr, tol = 1e-12)       # removes internal edges with length < tol (ape uses strict <)
    int_edges <- which(tr$edge[, 2] > n)
  }
  if (zero) {
    cand <- int_edges[tr$edge[int_edges, 1] != n + 1]
    tr$edge.length[sample(cand, 1)] <- 0
    tip_e <- which(tr$edge[, 2] <= n)
    tr$edge.length[sample(tip_e, 1)] <- 0   # also a zero-length terminal edge
  }
  if (negative) {
    cand <- which(tr$edge[, 2] > n & tr$edge.length > 0)
    tr$edge.length[sample(cand, 1)] <- -0.01234
  }
  tr
}

gen_unrooted_multi <- function(variant = "full") {
  sim <- suppressWarnings(coalescent.sim(n.ind = 40, n.snps = 300, n.subs = 1, n.snps.assoc = 5,
                                         assoc.prob = 100, n.phen.subs = 15, plot = FALSE, seed = 44))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  tr <- switch(variant,
               full = make_unrooted_multi_tree(tree),
               no_negative = make_unrooted_multi_tree(tree, negative = FALSE),
               no_negative_no_zero = make_unrooted_multi_tree(tree, negative = FALSE, zero = FALSE),
               unrooted_binary_only = make_unrooted_multi_tree(tree, negative = FALSE, zero = FALSE, multifurc = FALSE))
  s <- list(snps = sim$snps, phen = sim$phen, tree = tr)
  s <- relabel(s, "u", 404)
  s$snps <- colnames_loci(s$snps)
  s$notes <- c(sprintf("variant=%s. coalescent.sim(n.ind=40, n.snps=300, n.snps.assoc=5, seed=44); tree unrooted (trifurcating root),", variant),
               "two internal edges collapsed into multifurcations, a zero-length internal and terminal edge, one negative internal edge (-0.01234).")
  s$extra <- list(snps_assoc = sprintf("L%04d", sim$snps.assoc), variant = variant)
  s
}

# ---- 5. continuous --------------------------------------------------------
gen_continuous <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 50, n.snps = 500, n.subs = 1, n.snps.assoc = 8,
                                         assoc.prob = 100, n.phen.subs = 15, plot = FALSE, seed = 55))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  set.seed(505)
  b <- sim$phen - 1
  bm <- ape::rTraitCont(tree, model = "BM", sigma = 0.3)   # named by tip label
  phen <- 1.5 * b + bm[names(b)] + rnorm(length(b), 0, 0.2)
  phen <- round(phen, 6)     # keep text representation short
  names(phen) <- names(b)
  s <- relabel(list(snps = sim$snps, phen = phen, tree = tree), "c", 505)
  s$snps <- colnames_loci(s$snps)
  s$notes <- c("coalescent.sim(n.ind=50, n.snps=500, n.snps.assoc=8, seed=55). Continuous phenotype = 1.5*binary + BM(sigma=.3) + N(0,.2), rounded to 6 d.p.")
  s$extra <- list(snps_assoc = sprintf("L%04d", sim$snps.assoc))
  s
}

# ---- 6/7. categorical & discrete numeric ------------------------------------
multi_level_phen <- function(tree, b, seed, k) {
  # b: named 0/1; build k levels from b and clade memberships.
  set.seed(seed)
  n <- length(tree$tip.label)
  # pick internal nodes with 25%..50% of the tips below
  nodes <- (n + 1):(n + tree$Nnode)
  sz <- vapply(nodes, function(nd) length(tips_below(tree, nd)), integer(1))
  cand <- nodes[sz >= 0.15 * n & sz <= 0.5 * n]
  lev <- rep(1L, n); names(lev) <- tree$tip.label
  lev[names(b)[b == 1]] <- 2L
  extra_nodes <- sample(cand, min(length(cand), k - 2))
  for (j in seq_along(extra_nodes)) lev[tree$tip.label[tips_below(tree, extra_nodes[j])]] <- 2L + j
  # a little noise: flip ~6% of tips to a random level
  flip <- sample(n, round(0.06 * n))
  lev[flip] <- sample(seq_len(k), length(flip), replace = TRUE)
  lev
}

gen_categorical <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 50, n.snps = 500, n.subs = 1, n.snps.assoc = 8,
                                         assoc.prob = 100, n.phen.subs = 15, plot = FALSE, seed = 66))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  b <- sim$phen - 1
  lev <- multi_level_phen(tree, b, seed = 606, k = 4)
  stopifnot(length(unique(lev)) == 4, min(table(lev)) >= 3)
  phen <- c("alpha", "beta", "gamma", "delta")[lev]; names(phen) <- names(lev)
  s <- relabel(list(snps = sim$snps, phen = phen, tree = tree), "g", 606)
  # NOTE: locus names are "1".."500" (= column index) ON PURPOSE: the categorical pairwise post-hoc step of treeWAS()
  # does snps.sig <- sort(as.numeric(<locus names>)) and uses the result as COLUMN INDICES, so it only works with such names.
  colnames(s$snps) <- as.character(seq_len(ncol(s$snps)))
  s$notes <- c("coalescent.sim(n.ind=50, n.snps=500, n.snps.assoc=8, seed=66). 4-level string phenotype (alpha/beta/gamma/delta) built from the binary phen + clade labels + 6% noise.",
               "Run with phen.type = 'categorical'.")
  s$extra <- list(snps_assoc = as.character(sim$snps.assoc), level_counts = as.list(table(phen)))
  s
}

gen_discrete_numeric <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 50, n.snps = 400, n.subs = 1, n.snps.assoc = 6,
                                         assoc.prob = 100, n.phen.subs = 15, plot = FALSE, seed = 77))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  b <- sim$phen - 1
  lev <- multi_level_phen(tree, b, seed = 707, k = 5)
  stopifnot(length(unique(lev)) == 5, min(table(lev)) >= 2)
  phen <- c(1, 2, 3, 4, 5)[lev]; names(phen) <- names(lev)
  s <- relabel(list(snps = sim$snps, phen = phen, tree = tree), "d", 707)
  s$snps <- colnames_loci(s$snps)
  s$notes <- c("coalescent.sim(n.ind=50, n.snps=400, n.snps.assoc=6, seed=77). 5 integer levels 1..5 (clade structure + noise). Run with phen.type = 'discrete'.")
  s$extra <- list(snps_assoc = sprintf("L%04d", sim$snps.assoc), level_counts = as.list(table(phen)))
  s
}

# ---- 8. many_subs ---------------------------------------------------------
gen_many_subs <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 12, n.snps = 60, n.subs = 4, n.snps.assoc = 4,
                                         assoc.prob = 100, n.phen.subs = 6, plot = FALSE, seed = 88))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  tree <- ape::reorder.phylo(tree, "cladewise")
  n <- length(tree$tip.label)
  snps <- sim$snps
  # hand-made maximally homoplasic loci: alternate states across cherries / tips in tree order
  tips <- tree$tip.label
  # tip order along the cladewise tree = leaf order; alternate 0101... and 0011 0011 ...
  alt1 <- rep(c(0, 1), length.out = n)
  alt2 <- rep(c(0, 0, 1, 1), length.out = n)
  alt3 <- rep(c(1, 0, 0), length.out = n)
  alt4 <- rep(c(0, 1, 1, 0, 1), length.out = n)
  mk <- function(v) { x <- setNames(v, tips[ tree$edge[tree$edge[, 2] <= n, 2] ]); x[rownames(snps)] }
  extra_cols <- cbind(alt1 = mk(alt1), alt2 = mk(alt2), alt3 = mk(alt3), alt4 = mk(alt4))
  snps <- cbind(snps, extra_cols)
  s <- relabel(list(snps = snps, phen = sim$phen - 1, tree = tree), "m", 808)
  colnames(s$snps) <- sprintf("L%04d", seq_len(ncol(s$snps)))
  s$notes <- c("coalescent.sim(n.ind=12, n.snps=60, n.subs=4, n.snps.assoc=4, seed=88) + 4 hand-made alternating loci (last 4 columns). 12 tips, 22 edges.",
               "The Fitch score of a binary character on 12 tips is <= 6 < 22 edges, so the max(n.mts) > l.edge branch of snp.sim is unreachable via the default pipeline;",
               "the 'forced_nsubs' variant passes a user-supplied n.subs distribution reaching 25 substitutions to hit it.")
  s$extra <- list(snps_assoc = sprintf("L%04d", sim$snps.assoc), handmade = tail(colnames(s$snps), 4))
  s
}

# ---- writing ----------------------------------------------------------------
# ---- 9-14. datasets that exercise the bugs fixed in the reference R (validation/patches) ----------------
# Tree preparation of treeWAS(): reorder(pruningwise) + midpoint() (if unrooted) + the edge order of snp.sim.
x_topdown_valid <- function(tree) {
  tree <- ape::reorder.phylo(tree, "pruningwise")
  if (!ape::is.rooted(tree)) tree <- phangorn::midpoint(tree)
  tree <- ape::reorder.phylo(tree, "pruningwise")
  ix <- min(tree$edge[, 1]):max(tree$edge[, 1])
  x <- unlist(sapply(seq_along(ix), function(e) which(tree$edge[, 1] == ix[e])))
  seen <- rep(FALSE, max(tree$edge)); seen[setdiff(tree$edge[, 1], tree$edge[, 2])] <- TRUE
  ok <- TRUE
  for (i in x) { if (!seen[tree$edge[i, 1]]) ok <- FALSE; seen[tree$edge[i, 2]] <- TRUE }
  ok
}

# unrooted tree (-> midpoint) for which snp.sim's parent-id edge order is NOT a valid root-to-tips order
gen_midpoint_order <- function() {
  for (seed in 1:500) {
    sim <- suppressWarnings(coalescent.sim(n.ind = 30, n.snps = 240, n.subs = 1, n.snps.assoc = 4,
                                           assoc.prob = 100, n.phen.subs = 12, plot = FALSE, seed = seed))
    tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
    tree <- ape::unroot(tree)
    if (!ape::is.rooted(tree) && !x_topdown_valid(tree)) break
  }
  stopifnot(!x_topdown_valid(tree))
  phen <- sim$phen - 1; names(phen) <- names(sim$phen)
  s <- relabel(list(snps = sim$snps, phen = phen, tree = tree), "o", 909)
  s$snps <- colnames_loci(s$snps)
  s$notes <- c(sprintf("coalescent.sim(n.ind=30, n.snps=240, n.snps.assoc=4, seed=%d), tree unrooted (trifurcating root).", seed),
               "After midpoint() parent node ids are not all smaller than child ids: upstream snp.sim's edge order (sorted by parent id) is not a valid root-to-tips order.")
  s$extra <- list(coalescent_seed = seed, snps_assoc = sprintf("L%04d", sim$snps.assoc))
  s
}

# every locus has exactly 2 NAs (sapply() in the NA masking of the simulated snps returns a matrix)
gen_same_na <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 24, n.snps = 40, n.subs = 1, n.snps.assoc = 3,
                                         assoc.prob = 100, n.phen.subs = 8, plot = FALSE, seed = 123))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  phen <- sim$phen - 1; names(phen) <- names(sim$phen)
  snps <- sim$snps
  set.seed(1230)
  for (j in seq_len(ncol(snps))) snps[sample(nrow(snps), 2), j] <- NA
  s <- relabel(list(snps = snps, phen = phen, tree = tree), "e", 1230)
  s$snps <- colnames_loci(s$snps)
  s$notes <- "coalescent.sim(n.ind=24, n.snps=40, n.snps.assoc=3, seed=123); exactly 2 NAs (random rows) in EVERY locus."
  s$extra <- list(snps_assoc = sprintf("L%04d", sim$snps.assoc))
  s
}

# categorical phenotype with constant loci and non-numeric locus names
gen_monomorphic_cat <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 36, n.snps = 60, n.subs = 1, n.snps.assoc = 4,
                                         assoc.prob = 100, n.phen.subs = 10, plot = FALSE, seed = 77))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  b <- sim$phen - 1
  lev <- multi_level_phen(tree, b, seed = 707, k = 3)
  stopifnot(length(unique(lev)) == 3, min(table(lev)) >= 3)
  phen <- c("red", "green", "blue")[lev]; names(phen) <- names(lev)
  snps <- cbind(sim$snps, const0 = 0, const1 = 1, constNA = c(1, 1, NA, NA, rep(1, nrow(sim$snps) - 4)))
  s <- relabel(list(snps = snps, phen = phen, tree = tree), "c", 707)
  colnames(s$snps) <- sprintf("L%04d", seq_len(ncol(s$snps)))
  s$notes <- c("coalescent.sim(n.ind=36, n.snps=60, n.snps.assoc=4, seed=77) + 3 constant loci (last 3 columns: all 0, all 1, all 1 with 2 NAs).",
               "3-level string phenotype (red/green/blue); run with phen.type = 'categorical'.")
  s$extra <- list(constant_loci = tail(colnames(s$snps), 3))
  s
}

# rooted tree with polytomies (one with 4 children), binary phenotype, NO user n.subs
gen_multifurcating <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 30, n.snps = 200, n.subs = 1, n.snps.assoc = 4,
                                         assoc.prob = 100, n.phen.subs = 10, plot = FALSE, seed = 321))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  n <- length(tree$tip.label)
  set.seed(3210)
  ie <- which(tree$edge[, 2] > n)
  ie <- ie[tree$edge[ie, 1] != n + 1]          # not the edges at the root
  drop <- sample(ie, 6)
  tree$edge.length[drop] <- 0
  tree <- ape::di2multi(tree, tol = 1e-12)
  stopifnot(!ape::is.binary(tree), ape::is.rooted(tree))
  phen <- sim$phen - 1; names(phen) <- names(sim$phen)
  s <- relabel(list(snps = sim$snps, phen = phen, tree = tree), "f", 3210)
  s$snps <- colnames_loci(s$snps)
  s$notes <- c("coalescent.sim(n.ind=30, n.snps=200, n.snps.assoc=4, seed=321) with 6 internal edges collapsed (di2multi): rooted tree with polytomies.",
               "Run WITHOUT a user n.subs: upstream phangorn::fitch resolves the polytomies randomly.")
  s$extra <- list(n_nodes = tree$Nnode, snps_assoc = sprintf("L%04d", sim$snps.assoc))
  s
}

# tiny trees: 4 tips (all internal edges hit equally often) and 3 tips (a single internal edge)
gen_tiny <- function(n) {
  tree <- if (n == 4) ape::read.tree(text = "((t1:1,t2:1):1,(t3:1,t4:1):1);") else ape::read.tree(text = "((t1:1,t2:1):1,t3:1);")
  set.seed(40 + n)
  snps <- matrix(0, n, 40, dimnames = list(tree$tip.label, NULL))
  for (j in seq_len(40)) { repeat { v <- sample(0:1, n, replace = TRUE); if (length(unique(v)) == 2) break }; snps[, j] <- v }
  phen <- setNames(if (n == 4) c(0, 0, 1, 1) else c(0, 0, 1), tree$tip.label)
  s <- list(snps = snps, phen = phen, tree = tree)
  s <- relabel(s, "t", 400 + n)
  s$snps <- colnames_loci(s$snps)
  s$notes <- sprintf("%d tips, 40 random polymorphic loci; phen follows the tree.", n)
  s$extra <- list()
  s
}

# categorical phenotype (4 levels from the genotypes at two loci) with exactly ONE significant locus
gen_cat_one_sig <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 60, n.snps = 100, n.subs = 1, n.snps.assoc = 0, plot = FALSE, seed = 11))
  snps <- sim$snps; tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  fr <- colMeans(snps); j <- which(fr > 0.3 & fr < 0.7)[1:2]
  phen <- c("A", "B", "C", "D")[1 + snps[, j[1]] + 2 * snps[, j[2]]]; names(phen) <- rownames(snps)
  s <- relabel(list(snps = snps, phen = phen, tree = tree), "q", 1111)
  colnames(s$snps) <- sprintf("L%d", seq_len(ncol(s$snps)))
  s$notes <- "coalescent.sim(n.ind=60, n.snps=100, seed=11); 4-level phenotype = 1 + g(L_a) + 2 g(L_b); run with phen.type = 'categorical'; exactly one significant locus."
  s$extra <- list(loci_used = colnames(s$snps)[j])
  s
}

# a snps matrix with a single locus
gen_single_locus <- function() {
  sim <- suppressWarnings(coalescent.sim(n.ind = 30, n.snps = 60, n.subs = 1, n.snps.assoc = 3, assoc.prob = 100,
                                         n.phen.subs = 10, plot = FALSE, seed = 5))
  tree <- sim$tree; tree$tip.label <- as.character(tree$tip.label)
  phen <- sim$phen - 1; names(phen) <- names(sim$phen)
  snps <- sim$snps[, sim$snps.assoc[1], drop = FALSE]
  s <- relabel(list(snps = snps, phen = phen, tree = tree), "u", 505)
  colnames(s$snps) <- "L0001"
  s$notes <- "30 tips, one associated locus (the first planted locus of coalescent.sim seed=5); binary phenotype."
  s$extra <- list()
  s
}

write_dataset <- function(name, d, dir = file.path("validation", "datasets", name)) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tree <- d$tree
  tree$node.label <- NULL
  write_newick(tree, file.path(dir, "tree.nwk"))
  m <- d$snps
  # snps.tsv: 'id' + loci; 0/1/NA
  mm <- m; storage.mode(mm) <- "integer"
  big <- ncol(mm) > 5000
  write_tsv_matrix(mm, file.path(dir, if (big) "snps.tsv.gz" else "snps.tsv"))
  ph <- data.frame(id = names(d$phen), phen = unname(d$phen), stringsAsFactors = FALSE)
  # phenotype: write NA as NA, numbers with full precision
  ph_chr <- if (is.numeric(ph$phen)) { v <- fmt_dbl(ph$phen); v <- gsub("\"", "", v, fixed = TRUE); v[is.na(ph$phen)] <- "NA"; v } else { v <- as.character(ph$phen); v[is.na(v)] <- "NA"; v }
  writeLines(c("id\tphen", paste(ph$id, ph_chr, sep = "\t")), file.path(dir, "phen.tsv"))
  if (!is.null(d$snps_raw)) {
    mr <- d$snps_raw; storage.mode(mr) <- "integer"
    write_tsv_matrix(mr, file.path(dir, "snps_raw.tsv.gz"))
  }
  write_json(c(list(name = name, notes = arr(d$notes), n_individuals = nrow(m), n_loci = ncol(m)), d$extra),
             file.path(dir, "dataset.json"))
  invisible(dir)
}

# Read the inputs back from the files (this is what treeWAS is run on).
read_dataset_inputs <- function(dir) {
  tree <- ape::read.tree(file.path(dir, "tree.nwk"))
  sf <- if (file.exists(file.path(dir, "snps.tsv.gz"))) file.path(dir, "snps.tsv.gz") else file.path(dir, "snps.tsv")
  s <- read.delim(sf, check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA", colClasses = c(id = "character"))
  snps <- as.matrix(s[, -1, drop = FALSE]); rownames(snps) <- s$id
  p <- read.delim(file.path(dir, "phen.tsv"), stringsAsFactors = FALSE, na.strings = "NA", colClasses = c(id = "character"))
  phen <- setNames(p$phen, p$id)
  list(snps = snps, phen = phen, tree = tree)
}
