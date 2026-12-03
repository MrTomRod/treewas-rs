# Generate extra fixtures for the null SNP simulation (crates/treewas/src/simulate.rs):
# cases that the pipeline fixtures do not cover.
#
#   podman run --rm -v "$PWD":/work:z -w /work treewas-ref Rscript validation/gen_simulate_fixtures.R
#
# Output: crates/treewas/tests/fixtures/simulate/cases.json
#   * Poisson-parameter form of n.subs (zero rejection, per-locus reseeding), small and large mu
#   * continuous stream semantics: set.seed(s0) once, then snp.sim(seed = NULL)
#   * trees whose edge order is NOT a valid top-down order (after midpoint()):
#     R's own (buggy) result, reproduced by strict_r_edge_order = TRUE
#   * a named, non-aligned n.subs distribution
# snp.sim is run through the instrumented copy of validation/R/instrument.R, so
# that gen.root, n.mts, the sampled edges and the redraw iterations are recorded.

suppressMessages({ library(jsonlite); library(ape); library(phangorn); library(treeWAS) })
source("validation/R/instrument.R")

compute_x <- function(tree) {
  ix <- c(min(tree$edge[, 1]):max(tree$edge[, 1]))
  as.vector(unlist(sapply(seq_along(ix), function(e) which(tree$edge[, 1] == ix[e]))))
}
topdown_ok <- function(tree) {
  e <- tree$edge; x <- compute_x(tree)
  # an edge whose parent is an internal node must come after the edge into that parent
  pos <- integer(max(e)); pos[e[x, 2]] <- seq_along(x)
  all(vapply(seq_along(x), function(k) {
    p <- e[x[k], 1]; p == min(e[, 1]) || pos[p] < k
  }, logical(1)))
}

bits <- function(v) paste0(as.integer(v), collapse = "")
edges_of <- function(m) { m <- as.matrix(m); lapply(seq_len(ncol(m)), function(j) as.integer(which(m[, j]))) }

tree_json <- function(tr) list(edge = tr$edge, edge_length = tr$edge.length, tip_label = tr$tip.label,
                               order = attr(tr, "order"))

ps <- make_patched_snp_sim()

run_case <- function(name, tree, n_snps, n_subs, seed, start_seed = NULL, note = "") {
  .CAP$iters <- list(); .CAP$toRepeat0 <- NULL; .CAP$dist.prop <- NULL
  if (!is.null(start_seed)) set.seed(start_seed)
  out <- suppressWarnings(ps(n.snps = n_snps, n.subs = n_subs, n.snps.assoc = 0, assoc.prob = 100, tree = tree,
                             phen.loci = NULL, heatmap = FALSE, reconstruct = FALSE, row.names = NULL, seed = seed))
  snps <- out$snps
  tr <- .CAP$tree_in_snp_sim
  its <- lapply(seq_along(.CAP$iters), function(k) {
    it <- .CAP$iters[[k]]
    list(seed_i = if (is.na(it$seed_i)) NULL else it$seed_i, to_repeat = as.integer(it$toRepeat), edges_per_locus = edges_of(it$loci))
  })
  list(name = name, note = note, tree = tree_json(tr), x_topdown_ok = topdown_ok(tr),
       n_snps = n_snps,
       n_subs = if (!is.null(names(n_subs))) list(names = as.integer(names(n_subs)), counts = as.numeric(n_subs)) else list(poisson = n_subs),
       seed = seed, start_seed = start_seed,
       gen_root = bits(.CAP$gen.root), n_mts = as.integer(.CAP$n.mts),
       branch_gt = .CAP$branch_max_n_mts_gt_l_edge,
       initial_to_repeat = as.integer(.CAP$toRepeat0), initial_edges_per_locus = edges_of(.CAP$loci_init),
       redraws = its,
       tips = lapply(seq_len(nrow(snps)), function(i) bits(snps[i, ])), tip_rows = rownames(snps))
}

tr_small <- reorder.phylo(read.tree("validation/datasets/small_binary/tree.nwk"), "pruningwise")
tr_multi <- read.tree("validation/datasets/unrooted_multi/tree.nwk")
cat("small_binary rooted:", is.rooted(tr_small), " binary:", is.binary(tr_small), "\n")

# midpointed trees (treeWAS does reorder -> midpoint); look for ones whose order is not top-down
mids <- list()
cand <- list(multi = tr_multi)
set.seed(99)
for (k in 1:30) {
  r <- unroot(tr_small)
  r <- root(r, outgroup = sample(r$tip.label, 1), resolve.root = TRUE)
  cand[[paste0("rerooted", k)]] <- unroot(r)
}
for (nm in names(cand)) {
  m <- midpoint(reorder.phylo(cand[[nm]], "pruningwise"))
  m$edge.length[m$edge.length < 0] <- 0
  td <- topdown_ok(reorder.phylo(m, "pruningwise"))
  cat(nm, "topdown_ok after midpoint + pruningwise:", td, "\n")
  if (!td && length(mids) < 2) mids[[nm]] <- m
}
if (length(mids) == 0) stop("no tree with invalid x order found")

dist_small <- c(`1` = 180, `2` = 70, `3` = 30, `4` = 10, `5` = 2)
cases <- list(
  run_case("poisson_seeded", tr_small, 400, 1.3, seed = 3, note = "n.subs as Poisson parameter, zeros re-drawn with seed.i + 1"),
  run_case("poisson_bigmu", tr_small, 300, 12, seed = 4, note = "mu >= 10 (PTRS-like algorithm of rpois)"),
  run_case("poisson_noseed", tr_small, 300, 1.3, seed = NULL, start_seed = 6, note = "continuous stream"),
  run_case("dist_noseed", tr_small, 500, dist_small, seed = NULL, start_seed = 5, note = "continuous stream, distribution"),
  run_case("dist_named_gap", tr_small, 500, c(`1` = 300, `2` = 150, `4` = 50), seed = 2, note = "names 1,2,4 are filled to 1..4 with a zero"),
  run_case("dist_rounding", tr_small, 99, c(`1` = 1, `2` = 1, `3` = 1, `4` = 1), seed = 7, note = "round half to even + remainder added to the max")
)
for (nm in names(mids)) {
  cases[[length(cases) + 1]] <- run_case(paste0("midpoint_strict_", nm), mids[[nm]], 400, dist_small, seed = 1,
                                         note = "tree whose edges sorted by parent id are not top-down: R copies states from not-yet-computed parents")
}
dir.create("crates/treewas/tests/fixtures/simulate", recursive = TRUE, showWarnings = FALSE)
write(toJSON(cases, auto_unbox = TRUE, digits = NA, null = "null", na = "null"),
      "crates/treewas/tests/fixtures/simulate/cases.json")
cat("wrote", length(cases), "cases\n")
