# Instrumentation of the treeWAS internals WITHOUT modifying vendor/treeWAS.
#
# We re-parse vendor/treeWAS/R/snp.sim.R and vendor/treeWAS/R/reconstruct.R at runtime,
# insert recording hooks (`.CAP$...`) into `snp.sim` and `asr` with exact-text
# patches (each anchor is asserted to match the expected number of times),
# and swap the patched functions into the treeWAS namespace for the duration of
# an instrumented run.  The patched functions are behaviourally identical (hooks
# only read local variables); this is verified by comparing the full treeWAS()
# result of a plain run with that of an instrumented run (see gen_fixtures.R).
#
# Everything captured lives in the global environment object `.CAP`.

.CAP <- new.env()

REF_R_DIR <- "vendor/treeWAS/R"

patch_text <- function(txt, anchor, replacement, expect = 1, which = NULL) {
  # `txt` is a single string. `anchor` is a fixed string. If `which` is NULL all
  # occurrences must number `expect` and the replacement is applied to all of
  # them; else only occurrence number `which` is replaced.
  loc <- gregexpr(anchor, txt, fixed = TRUE)[[1]]
  n <- if (loc[1] == -1) 0 else length(loc)
  if (n != expect) stop(sprintf("patch anchor '%s' matched %d times (expected %d)", anchor, n, expect))
  rep_one <- function(txt, pos, len, r) paste0(substr(txt, 1, pos - 1), r, substr(txt, pos + len, nchar(txt)))
  idx <- if (is.null(which)) rev(seq_len(n)) else which
  for (k in idx) {
    r <- if (is.function(replacement)) replacement(k) else replacement
    txt <- rep_one(txt, loc[k], nchar(anchor), r)
  }
  txt
}

patched_fun <- function(file, fname, patches) {
  txt <- paste(readLines(file.path(REF_R_DIR, file), warn = FALSE), collapse = "\n")
  for (p in patches) {
    txt <- do.call(patch_text, c(list(txt = txt), p))
  }
  env <- new.env(parent = asNamespace("treeWAS"))
  exprs <- parse(text = txt, keep.source = FALSE)
  for (e in exprs) eval(e, env)
  f <- get(fname, envir = env)
  environment(f) <- asNamespace("treeWAS")
  f
}

make_patched_snp_sim <- function() {
  txt <- paste(readLines(file.path(REF_R_DIR, "snp.sim.R"), warn = FALSE), collapse = "\n")
  common <- list(
    list(anchor = "gen.root <- sample(c(TRUE, FALSE), gen.size, replace=TRUE)",
         replacement = paste0("gen.root <- sample(c(TRUE, FALSE), gen.size, replace=TRUE)\n",
                              "  .CAP$gen.root <- gen.root; .CAP$x <- x; .CAP$edge <- tree$edge; .CAP$tree_in_snp_sim <- tree")),
    list(anchor = "## make n.mts, a vector of length ncol(snps)",
         replacement = ".CAP$dist.prop <- dist.prop\n      ## make n.mts, a vector of length ncol(snps)"),
    list(anchor = "l.edge <- length(tree$edge.length)",
         replacement = ".CAP$n.mts <- n.mts; .CAP$gen.size <- gen.size; .CAP$polyfix_seed0 <- seed\n  l.edge <- length(tree$edge.length)"),
    list(anchor = "while(length(toRepeat) > 0){",
         replacement = ".CAP$toRepeat0 <- toRepeat; .CAP$iters <- list()\n  while(length(toRepeat) > 0){"))
  if (grepl(".sim.draw.edges(n.mts, l.edge", txt, fixed = TRUE)) {
    # reference (patched) snp.sim: per-edge lists of loci (repeats kept)
    spec <- c(common, list(
      list(anchor = "  snps.loci <- .sim.edge.loci(.sim.draw.edges(n.mts, l.edge, tree$edge.length), l.edge)\n",
           replacement = paste0("  .CAP$branch_max_n_mts_gt_l_edge <- (max(n.mts) > l.edge)\n",
                                "  snps.loci <- .sim.edge.loci(.sim.draw.edges(n.mts, l.edge, tree$edge.length), l.edge)\n",
                                "  .CAP$loci_init <- snps.loci\n")),
      list(anchor = "    snps.loci <- .sim.edge.loci(.sim.draw.edges(n.mts[toRepeat], l.edge, tree$edge.length), l.edge)\n",
           replacement = paste0("    snps.loci <- .sim.edge.loci(.sim.draw.edges(n.mts[toRepeat], l.edge, tree$edge.length), l.edge)\n",
                                "    .CAP$iters[[length(.CAP$iters) + 1]] <- list(seed_i = if(!is.null(seed)) seed.i else NA, ",
                                "toRepeat = toRepeat, n_mts = n.mts[toRepeat], replace = any(n.mts[toRepeat] > l.edge), loci = snps.loci)\n"))))
  } else {
    spec <- c(common, list(
      list(anchor = "if(max(n.mts) > l.edge){",
           replacement = ".CAP$branch_max_n_mts_gt_l_edge <- (max(n.mts) > l.edge)\n  if(max(n.mts) > l.edge){"),
      # first occurrence: the logical (edge x locus) matrix of the initial draw
      list(anchor = "snps.loci <- sapply(c(1:nrow(snps.loci)),", expect = 2, which = 1,
           replacement = ".CAP$loci_init <- snps.loci\n  snps.loci <- sapply(c(1:nrow(snps.loci)),"),
      # second occurrence: inside the while loop (redraw of non-polymorphic loci)
      list(anchor = "snps.loci <- sapply(c(1:nrow(snps.loci)),", expect = 2, which = 2,
           replacement = paste0(
             ".CAP$iters[[length(.CAP$iters) + 1]] <- list(seed_i = if(!is.null(seed)) seed.i else NA, ",
             "toRepeat = toRepeat, n_mts = n.mts[toRepeat], ",
             "replace = (max(n.mts[toRepeat]) > length(tree$edge.length)), loci = snps.loci)\n",
             "    snps.loci <- sapply(c(1:nrow(snps.loci)),"))))
  }
  patched_fun("snp.sim.R", "snp.sim", spec)
}

make_patched_asr <- function() {
  patched_fun("reconstruct.R", "asr", list(
    list(anchor = "## Arg checks:",
         replacement = paste0(".CAP$asr[[length(.CAP$asr) + 1]] <- list(in_type = type, in_method = method, ",
                              "is_matrix = is.matrix(var), unique.cols = unique.cols)\n  ## Arg checks:")),
    list(anchor = "output <- var.rec",
         replacement = paste0(".CAP$asr[[length(.CAP$asr)]]$final_type <- type; ",
                              ".CAP$asr[[length(.CAP$asr)]]$final_method <- method\n  output <- var.rec"))
  ))
}

# Run `expr_fun()` with patched snp.sim/asr installed in the treeWAS namespace.
with_instrumentation <- function(expr_fun) {
  ns <- asNamespace("treeWAS")
  orig <- list(snp.sim = get("snp.sim", envir = ns), asr = get("asr", envir = ns),
               get.fitch.n.mts = get("get.fitch.n.mts", envir = ns))
  .CAP$fitch_out <- NULL; .CAP$fitch_tree_binary <- NULL
  .CAP$asr <- list(); .CAP$snp_sim_calls <- list()
  ps <- make_patched_snp_sim(); pa <- make_patched_asr()
  # wrap snp.sim so that each call's raw output (pre NA-masking) is kept
  ps_wrapped <- function(...) {
    .CAP$iters <- list(); .CAP$toRepeat0 <- NULL; .CAP$dist.prop <- NULL
    out <- ps(...)
    .CAP$snp_sim_out <- out
    out
  }
  environment(ps_wrapped) <- list2env(list(ps = ps), parent = ns)
  assignInNamespace("snp.sim", ps_wrapped, ns = "treeWAS")
  assignInNamespace("asr", pa, ns = "treeWAS")
  # record what get.fitch.n.mts returned (phangorn::fitch resolves multifurcations with
  # multi2di(), i.e. RANDOMLY, using whatever the RNG state is at that moment)
  fitch_wrapped <- function(x, tree, snps = NULL) {
    out <- orig_fitch(x = x, tree = tree, snps = snps)
    .CAP$fitch_out <- out; .CAP$fitch_tree_binary <- ape::is.binary(tree)
    out
  }
  environment(fitch_wrapped) <- list2env(list(orig_fitch = orig$get.fitch.n.mts), parent = ns)
  assignInNamespace("get.fitch.n.mts", fitch_wrapped, ns = "treeWAS")
  on.exit({
    assignInNamespace("get.fitch.n.mts", orig$get.fitch.n.mts, ns = "treeWAS")
    assignInNamespace("snp.sim", orig$snp.sim, ns = "treeWAS")
    assignInNamespace("asr", orig$asr, ns = "treeWAS")
  })
  expr_fun()
}
