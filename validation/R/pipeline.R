# Run treeWAS (plain + instrumented) on a dataset and dump every pipeline stage.
# Sourced by validation/gen_fixtures.R.  See validation/FIXTURES.md for formats.

suppressMessages({ library(treeWAS); library(ape) })

TESTS_ALL <- c("terminal", "simultaneous", "subsequent")
TESTS <- TESTS_ALL
BIG_SIM_COLS <- 20000          # above this the simulated matrices are stored compactly
FX_TMP <- file.path("scratch", "fx_tmp")
FX_PRE_SEED <- 2024L        # set.seed() immediately before every treeWAS() call made by the generator

# ---- helpers ------------------------------------------------------------
compute_x <- function(tree) {
  ix <- c(min(tree$edge[, 1]):max(tree$edge[, 1]))
  as.vector(unlist(sapply(c(1:length(ix)), function(e) which(tree$edge[, 1] == ix[e]))))
}

x_topdown_ok <- function(tree, x) {
  seen <- min(tree$edge[, 1])
  for (i in x) {
    if (!(tree$edge[i, 1] %in% seen)) return(FALSE)
    seen <- c(seen, tree$edge[i, 2])
  }
  TRUE
}

arr_list <- function(l) lapply(l, function(v) arr(v))
nm <- function(x) arr(unname(x))
bitstring <- function(b) paste(as.integer(b), collapse = "")

git_commit <- function(dir) {
  gd <- file.path(dir, ".git")
  if (file.exists(gd) && !dir.exists(gd)) {  # git submodule: `.git` is a file "gitdir: <path>"
    gl <- sub("^gitdir: ", "", readLines(gd, warn = FALSE)[1])
    gd <- normalizePath(file.path(dir, gl), mustWork = FALSE)
  }
  if (!file.exists(file.path(gd, "HEAD"))) return(Sys.getenv("TREEWAS_GIT_COMMIT", "unknown"))
  head <- readLines(file.path(gd, "HEAD"), warn = FALSE)
  if (grepl("^ref: ", head)) {
    ref <- sub("^ref: ", "", head)
    f <- file.path(gd, ref)
    if (file.exists(f)) return(readLines(f, warn = FALSE)[1])
    pr <- file.path(gd, "packed-refs")
    if (file.exists(pr)) { l <- readLines(pr, warn = FALSE); hit <- grep(paste0(" ", ref, "$"), l, value = TRUE); if (length(hit)) return(sub(" .*", "", hit[1])) }
    return("unknown")
  }
  head
}

effective_phen_type <- function(phen_in, phen.type) {
  v <- phen_in[!is.na(phen_in)]
  if (length(unique(v)) == 2) {
    if (!is.null(phen.type) && phen.type == "continuous") "continuous (user override on binary)" else "binary"
  } else {
    if (!Hmisc::all.is.numeric(as.character(v))) "categorical (forced: non-numeric with >2 levels)"
    else if (!is.null(phen.type)) phen.type else "continuous"
  }
}

pkg_versions <- function() {
  as.list(sapply(c("ape", "phangorn", "phytools", "adegenet", "Hmisc", "scales", "treeWAS"),
                 function(p) as.character(packageVersion(p))))
}

# ---- the run (plain + instrumented) ---------------------------------------
COMMON_ARGS <- list(seed = 1, plot.tree = FALSE, plot.manhattan = FALSE, plot.null.dist = FALSE,
                    plot.null.dist.pairs = FALSE)   # 'grid' default would draw plots (no numeric effect)

run_treewas_once <- function(inp, args, instrument = FALSE) {
  args <- modifyList(COMMON_ARGS, args)
  warns <- character()
  t0 <- proc.time()[["elapsed"]]
  stdout <- character()
  runner <- function() {
    set.seed(FX_PRE_SEED)   # fixture-only: RNG state before treeWAS() (matters for multi2di in fitch and max.col ties in ancestral.pml)
    stdout <<- capture.output(
      r <- do.call(treeWAS::treeWAS, c(list(snps = inp$snps, phen = inp$phen, tree = inp$tree), args)))
    r
  }
  out <- withCallingHandlers(
    tryCatch({
      r <- if (instrument) with_instrumentation(runner) else runner()
      list(res = r)
    }, error = function(e) list(error = conditionMessage(e), error_call = paste(deparse(conditionCall(e)), collapse = " "))),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  out$warnings <- warns
  out$stdout <- stdout
  out$seconds <- proc.time()[["elapsed"]] - t0
  out
}

# Full-result equality; returns list(identical=, detail=)
compare_results <- function(a, b) {
  if (identical(a, b)) return(list(identical = TRUE, detail = "identical()"))
  d <- all.equal(a, b, tolerance = 0)
  list(identical = FALSE, detail = paste(utils::head(as.character(d), 20), collapse = " | "))
}

# ---- dumping --------------------------------------------------------------
sig_entry <- function(r) {
  sg <- r$sig.snps
  list(sig_thresh = unname(r$sig.thresh),
       min_p_value = unname(r$min.p.value),
       n_sig = if (is.data.frame(sg)) nrow(sg) else 0L,
       sig_snps = if (is.data.frame(sg)) list(names = nm(rownames(sg)), table = `rownames<-`(sg, NULL)) else list(message = sg),
       p_vals = nm(r$p.vals))
}

norm_combined <- function(v) if (all(is.na(v))) arr(character()) else arr(as.character(v))

dump_combos <- function(res, dat, ctx, big) {
  p.value <- ctx$args$p.value; if (is.null(p.value)) p.value <- 0.01
  combos <- list(list("bonf", "count"), list("fdr", "count"), list("bonf", "density"),
                 list("fdr", "density"), list(FALSE, "count"))
  out <- list()
  loci <- colnames(dat$snps)
  for (t in TESTS) {
    cd <- res[[t]]$corr.dat; cs <- res[[t]]$corr.sim
    lst <- list()
    for (cb in combos) {
      key <- paste0(cb[[1]], "/", cb[[2]])
      msgs <- character()
      g <- tryCatch({
        capture.output(g <- withCallingHandlers(
          treeWAS::get.sig.snps(corr.dat = cd, corr.sim = cs, snps.names = loci, test = t, p.value = p.value,
                                p.value.correct = cb[[1]], p.value.by = cb[[2]]),
          warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") }))
        g
      }, error = function(e) e)
      if (inherits(g, "error")) {
        lst[[key]] <- list(p_value_correct = as.character(cb[[1]]), p_value_by = cb[[2]], error = conditionMessage(g))
        next
      }
      e <- list(p_value_correct = as.character(cb[[1]]), p_value_by = cb[[2]], p_value = p.value,
                sig_thresh = unname(g$sig.thresh),
                n_sig = length(g$sig.snps), sig_snps = nm(g$sig.snps), sig_snps_names = nm(g$sig.snps.names),
                sig_corrs = nm(g$sig.corrs), sig_p_vals = nm(g$sig.p.vals),
                p_vals_equal_default = identical(unname(g$p.vals), unname(res[[t]]$p.vals)),
                warnings = arr(unique(msgs)))
      if (identical(cb[[1]], "fdr")) {
        pv <- treeWAS:::.get.p.vals(abs(cs), corr.dat = NULL, fisher.test = TRUE)
        pv <- sort(pv, decreasing = TRUE)
        p.fdr <- p.adjust(pv, method = "fdr", n = length(pv) * 1)
        pth <- quantile(p.fdr, probs = 1 - p.value)
        e$fdr_intermediate <- list(n_adjust = length(pv), p_thresh = unname(pth),
                                   p_sim_sorted_desc = if (big) NULL else nm(pv),
                                   p_fdr = if (big) NULL else nm(p.fdr))
      }
      if (cb[[2]] == "density") {
        d <- density(abs(cs))
        e$density <- list(bw = d$bw, n = d$n, x_min = min(d$x), x_max = max(d$x))
      }
      lst[[key]] <- e
    }
    out[[t]] <- lst
  }
  out
}

dump_scores_direct <- function(res, dat, ctg) {
  cp <- list(); consistency <- list()
  warns <- character()
  wh <- function(expr) withCallingHandlers(expr, warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  phen <- dat$phen
  tt <- function(s, cpv) wh(treeWAS::terminal.test(snps = s, phen = phen, correct.prop = cpv, categorical = ctg))
  st <- function(s, cpv) wh(treeWAS::subsequent.test(snps.reconstruction = s, phen.reconstruction = dat$phen.reconstruction,
                                                      tree = dat$tree, correct.prop = cpv, categorical = ctg))
  cp$terminal <- list(corr_dat = nm(tt(dat$snps, TRUE)), corr_sim = nm(tt(dat$snps.sim, TRUE)))
  cp$subsequent <- list(corr_dat = nm(st(dat$snps.reconstruction, TRUE)), corr_sim = nm(st(dat$snps.sim.reconstruction, TRUE)))
  # consistency of the direct-call path with the scores inside treeWAS (correct.prop = FALSE)
  d0 <- list(terminal = c(tt(dat$snps, FALSE), tt(dat$snps.sim, FALSE)), subsequent = c(st(dat$snps.reconstruction, FALSE), st(dat$snps.sim.reconstruction, FALSE)))
  consistency$terminal_direct_equals_in_pipeline <- identical(unname(d0$terminal), unname(c(res$terminal$corr.dat, res$terminal$corr.sim)))
  consistency$subsequent_direct_equals_in_pipeline <- identical(unname(d0$subsequent), unname(c(res$subsequent$corr.dat, res$subsequent$corr.sim)))
  list(correct_prop_true = cp, consistency = consistency, ctg = ctg, warnings = arr(unique(warns)))
}

dump_sim_internals <- function(cap, big) {
  # m: logical (edge x locus) matrix (upstream snp.sim) or, for the patched snp.sim, a list over the edges with the
  # loci hit on each edge (once per hit); n_loci: number of loci of the draw
  edges_of <- function(m, n_loci = NULL) {
    if (is.list(m) && !is.matrix(m)) {
      return(lapply(seq_len(n_loci), function(j) arr(unlist(lapply(seq_along(m), function(i) rep(i, sum(m[[i]] == j)))))))
    }
    m <- as.matrix(m); lapply(seq_len(ncol(m)), function(j) arr(which(m[, j])))
  }
  its <- cap$iters
  iters <- lapply(seq_along(its), function(k) {
    it <- its[[k]]
    after <- if (k < length(its)) its[[k + 1]]$toRepeat else integer(0)
    list(iter = k, seed_i = it$seed_i, replace_all = it$replace, to_repeat = nm(it$toRepeat), n_mts = nm(it$n_mts),
         edges_per_locus = edges_of(it$loci, length(it$toRepeat)), to_repeat_after_this_iter = nm(after))
  })
  init <- cap$loci_init
  n_init <- if (is.list(init) && !is.matrix(init)) length(cap$n.mts) else ncol(as.matrix(init))
  list(n_edges = nrow(cap$edge), gen_size = cap$gen.size,
       gen_root_bits = bitstring(cap$gen.root),
       x = nm(cap$x),
       n_mts = nm(cap$n.mts),
       dist_prop = if (is.null(cap$dist.prop)) NULL else nm(cap$dist.prop),
       branch_max_n_mts_gt_l_edge = cap$branch_max_n_mts_gt_l_edge,
       initial_draw_n_loci_in_matrix = n_init,
       initial_draw_note = "edges_per_locus[j] = 1-based edge rows (of the pruningwise tree in tree.json) that received a mutation for sim locus j. If branch_max_n_mts_gt_l_edge is true the R code only keeps the matrix of the LAST locus (initial_draw_n_loci_in_matrix == 1): see FIXTURES.md.",
       initial_edges_per_locus = edges_of(init, n_init),
       initial_to_repeat = nm(cap$toRepeat0),
       n_redraw_iterations = length(iters),
       redraw_iterations = iters)
}

tree_stage_json <- function(tr) list(edge = tr$edge, edge_length = nm(tr$edge.length), tip_label = nm(tr$tip.label),
                                      node_label = nm(tr$node.label), Nnode = tr$Nnode, order_attr = attr(tr, "order"),
                                      is_rooted = is.rooted(tr), is_binary = is.binary(tr))

# Replicates the tree handling of treeWAS() step by step (reorder -> midpoint -> node labels -> drop.tip x2 -> negative -> 0)
tree_stages <- function(inp, dat) {
  t0 <- inp$tree
  t1 <- reorder.phylo(t0, order = "pruningwise")
  was_rooted <- is.rooted(t1)
  t2 <- if (!was_rooted) phangorn::midpoint(t1) else t1
  if (is.null(t2$node.label)) t2$node.label <- paste("NODE", c((length(t2$tip.label) + 1):max(t2$edge)), sep = "_")
  ph_na <- names(which(is.na(inp$phen)))
  t3 <- t2
  if (length(ph_na)) t3 <- drop.tip(t3, tip = ph_na)
  allna <- setdiff(rownames(inp$snps)[rowSums(is.na(inp$snps)) == ncol(inp$snps)], ph_na)
  t3b <- t3
  if (length(allna)) t3b <- drop.tip(t3b, tip = allna)
  t4 <- t3b
  neg <- which(t4$edge.length < 0)
  if (length(neg)) t4$edge.length[neg] <- 0
  fin <- dat$tree
  match <- identical(unname(t4$edge), unname(fin$edge)) && identical(t4$edge.length, fin$edge.length) &&
    identical(t4$tip.label, fin$tip.label) && identical(t4$node.label, fin$node.label)
  list(description = "Stage-by-stage replication of treeWAS tree handling. input = ape::read.tree(tree.nwk); after_reorder = reorder.phylo(pruningwise); after_midpoint only if the tree was unrooted; node labels NODE_<id> assigned if absent; after_drop_phen_na = drop.tip(phen-NA individuals); after_drop_allna = drop.tip(all-NA genotype rows); final = negatives set to 0 (== treeWAS dat$tree).",
       input = tree_stage_json(t0), after_reorder = tree_stage_json(t1), midpoint_applied = !was_rooted,
       after_midpoint = if (!was_rooted) tree_stage_json(t2) else NULL, node_labels_assigned_after_midpoint = nm(t2$node.label),
       dropped_phen_na = nm(ph_na), after_drop_phen_na = if (length(ph_na)) tree_stage_json(t3) else NULL,
       dropped_all_na_genotype = nm(allna), after_drop_allna = if (length(allna)) tree_stage_json(t3b) else NULL,
       negative_edge_indices_set_to_zero = nm(neg), final = tree_stage_json(t4), final_equals_treeWAS_dat_tree = match)
}

dump_pipeline <- function(outdir, ctx) {
  # tests actually run (a terminal-only run has no reconstructions)
  TESTS <<- if (is.null(ctx$args$test)) TESTS_ALL else ctx$args$test
  on.exit(TESTS <<- TESTS_ALL)
  has_rec <- any(c("simultaneous", "subsequent") %in% TESTS)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  res <- ctx$res; dat <- res$dat; cap <- ctx$cap; inp <- ctx$inp; args <- ctx$args
  ctg <- identical(args$phen.type, "categorical")
  big <- ncol(dat$snps.sim) > BIG_SIM_COLS
  loci <- colnames(dat$snps)
  # ---- tree
  tr_ret <- dat$tree
  tr <- reorder.phylo(tr_ret, order = "pruningwise")
  x <- compute_x(tr)
  tree_json <- list(
    description = "Tree as used downstream (reorder.phylo(dat$tree, 'pruningwise'); every downstream function reorders itself to this). Node ids 1..n are tips, n+1.. internal (root = n+1).",
    edge = tr$edge, edge_length = nm(tr$edge.length), tip_label = nm(tr$tip.label), node_label = nm(tr$node.label),
    n_tips = length(tr$tip.label), Nnode = tr$Nnode, order = attr(tr, "order"),
    x_edge_processing_order = nm(x), x_topdown_ok = x_topdown_ok(tr, x),
    x_equals_snp_sim_x = identical(x, cap$x),
    edge_equals_snp_sim_edge = identical(unname(tr$edge), unname(cap$edge)),
    as_returned_by_treeWAS = list(edge = tr_ret$edge, edge_length = nm(tr_ret$edge.length), order_attr = attr(tr_ret, "order"),
                                  node_label = nm(tr_ret$node.label)))
  write_json_auto(tree_json, file.path(outdir, "tree.json"))
  write_newick(tr, file.path(outdir, "tree.nwk"))
  ts <- tree_stages(inp, dat)
  write_json_auto(ts, file.path(outdir, "tree_stages.json"))
  # ---- cleaned inputs
  write_tsv_matrix(dat$snps, file.path(outdir, "snps_clean.tsv.gz"))
  kept_in <- inp$phen[names(dat$phen)]
  write_json(list(description = "phen as passed to the association tests (numeric), in tree tip order",
                  names = nm(names(dat$phen)), values = nm(dat$phen),
                  input_values = nm(kept_in),
                  levels_sorted = nm(levels(as.factor(kept_in))),
                  n_levels = length(unique(kept_in))), file.path(outdir, "phen_clean.json"))
  # ---- n.subs
  fitch <- if (!is.null(cap$fitch_out)) cap$fitch_out else treeWAS::get.fitch.n.mts(x = dat$snps, tree = dat$tree)
  write_json_auto(list(description = "fitch_per_locus: get.fitch.n.mts(snps_clean, tree) (NA = ambiguity). n_subs_table: vector passed to snp.sim (entry i = number of loci with i substitutions, names 1..max). ",
                       fitch_per_locus = nm(fitch),
                       fitch_table = nm(as.vector(table(fitch))), fitch_table_names = nm(names(table(fitch))),
                       n_subs_passed_to_snp_sim = nm(dat$n.subs), n_subs_names = nm(names(dat$n.subs)),
                       n_subs_user_supplied = !is.null(ctx$args$n.subs),
                       fitch_tree_is_binary = cap$fitch_tree_binary,
                       fitch_uses_random_multi2di = !is.null(cap$fitch_tree_binary) && !cap$fitch_tree_binary,
                       n_subs_equals_tabulated_fitch = identical(unname(as.numeric(dat$n.subs)),
                                                                  { tb <- table(fitch); noms <- as.numeric(names(tb)); v <- rep(0, max(noms)); for (i in seq_len(max(noms))) if (i %in% noms) v[i] <- tb[which(noms == i)]; v }),
                       fitch_score_zero_loci_dropped_from_n_subs = sum(fitch == 0),
                       sim_dist_prop_rounded_to_gen_size = if (is.null(cap$dist.prop)) NULL else nm(cap$dist.prop)),
                  file.path(outdir, "n_subs.json"))
  # ---- reconstructions of real data
  uq <- treeWAS::get.unique.matrix(dat$snps, MARGIN = 2)
  snps_index <- uq$index
  if (!is.null(dat$snps.reconstruction)) {
    if (big) {
      write_tsv_matrix(dat$snps.reconstruction[, !duplicated(snps_index), drop = FALSE], file.path(outdir, "snps_rec_unique.tsv.gz"))
    } else {
      write_tsv_matrix(dat$snps.reconstruction, file.path(outdir, "snps_rec.tsv.gz"))
    }
  }
  write_json_auto(list(description = "snps_index[j] = 1-based index (into the unique-pattern columns, in first-occurrence order) of original column j of snps_clean; unique columns = columns of snps_clean at first occurrence.",
                       n_unique = ncol(uq$unique.data), snps_index = nm(snps_index)), file.path(outdir, "snps_index.json"))
  if (has_rec) write_json_auto(list(names = nm(names(dat$phen.reconstruction)), values = nm(dat$phen.reconstruction),
                       class = class(dat$phen.reconstruction)[1]), file.path(outdir, "phen_rec.json"))
  # ---- simulation
  sim_dir <- file.path(outdir, "sim")
  raw <- cap$snp_sim_out$snps
  write_json_auto(dump_sim_internals(cap, big), file.path(sim_dir, "internals.json"))
  sim_uq <- treeWAS::get.unique.matrix(dat$snps.sim, MARGIN = 2)
  write_json_auto(list(description = "unique-pattern index of snps_sim AFTER NA masking (1-based, first-occurrence order)",
                       n_unique = ncol(sim_uq$unique.data), snps_sim_index = nm(sim_uq$index)), file.path(sim_dir, "snps_sim_index.json"))
  if (!big) {
    write_tsv_matrix(raw, file.path(sim_dir, "snps_sim_raw.tsv.gz"))
    write_tsv_matrix(dat$snps.sim, file.path(sim_dir, "snps_sim.tsv.gz"))
    if (has_rec) write_tsv_matrix(dat$snps.sim.reconstruction, file.path(sim_dir, "snps_sim_rec.tsv.gz"))
  } else {
    if (!isTRUE(ctx$slim)) write_hex_matrix(raw, file.path(sim_dir, "snps_sim_raw.hex.gz"))
    write_tsv_matrix(raw[, 1:2000, drop = FALSE], file.path(sim_dir, "snps_sim_raw_first2000.tsv.gz"))
    write_tsv_matrix(dat$snps.sim[, 1:2000, drop = FALSE], file.path(sim_dir, "snps_sim_first2000.tsv.gz"))
    dig <- list(raw_md5 = matrix_digest(raw, FX_TMP), masked_md5 = matrix_digest(dat$snps.sim, FX_TMP),
                raw_colsums = NULL)
    write_json(c(dig, list(description = "md5 of text made of one line per row (tree tip order): chars 1/0/N (N=NA), '\\n' terminated. raw = snp.sim output before NA masking, masked = after NA masking (the matrix scored by the tests).",
                           n_rows = nrow(raw), n_cols = ncol(raw), n_na_masked = sum(is.na(dat$snps.sim)),
                           raw_colsums_first2000 = nm(colSums(raw[, 1:2000])))),
               file.path(sim_dir, "digest.json"))
  }
  # ---- scores
  sc <- lapply(TESTS, function(t) list(corr_dat = nm(res[[t]]$corr.dat), corr_sim = nm(res[[t]]$corr.sim)))
  names(sc) <- TESTS
  sc_file <- NULL  # set below; json round trip check afterwards
  write_json_auto(c(list(description = "Association scores. corr_dat[j] for locus j of snps_clean; corr_sim[j] for column j of snps_sim (masked). correct.prop = FALSE (default) unless stated.",
                         loci = nm(loci)), sc), file.path(outdir, "scores.json"))
  # JSON round trip (jsonlite) must reproduce the doubles bit-for-bit
  sc_path <- file.path(outdir, if (file.exists(file.path(outdir, "scores.json.gz"))) "scores.json.gz" else "scores.json")
  rj <- jsonlite::fromJSON(if (grepl("gz$", sc_path)) gzfile(sc_path) else sc_path, simplifyVector = TRUE)
  rt <- vapply(TESTS, function(t) identical(as.numeric(rj[[t]]$corr_dat), as.numeric(res[[t]]$corr.dat)) &&
                 identical(as.numeric(rj[[t]]$corr_sim), as.numeric(res[[t]]$corr.sim)), logical(1))
  if (!all(rt)) warning("JSON round trip of scores NOT exact")
  json_roundtrip_exact <- all(rt)
  if (!isTRUE(ctx$slim) && has_rec) {
    dsc <- dump_scores_direct(res, dat, ctg)
    write_json_auto(c(list(description = "Direct calls of terminal.test / subsequent.test with correct.prop = TRUE on the same inputs (no effect when categorical=TRUE)."), dsc),
                    file.path(outdir, "scores_correct_prop.json"))
  }
  # ---- significance
  sig <- lapply(TESTS, function(t) sig_entry(res[[t]])); names(sig) <- TESTS
  comb <- res$treeWAS.combined
  sig$treeWAS.combined <- list(combined = norm_combined(comb$treeWAS.combined),
                               per_test = lapply(comb$treeWAS, norm_combined))
  write_json_auto(c(list(description = "Default treeWAS significance (p.value, p.value.correct, p.value.by as in meta.json). sig_snps.names = row names (locus names); table columns SNP.locus (1-based index into snps_clean columns), p.value, score, + G1P1/G0P0/G1P0/G0P1 (binary) or G0P<level>/G1P<level> (categorical). treeWAS.combined = sorted unique names.")
                    , sig), file.path(outdir, "sig.json"))
  combos <- dump_combos(res, dat, ctx, big)
  write_json_auto(c(list(description = "get.sig.snps called directly on the pipeline corr.dat/corr.sim for several correct/by combinations. sig_snps are 1-based indices in the order returned by R (descending |score|)."), combos),
                  file.path(outdir, "sig_combos.json"))
  # ---- pairwise
  if (ctg && !is.null(res$pairwise)) {
    pw <- res$pairwise
    if (is.null(pw$pairwise.combined)) {
      write_json(list(message = "No significant SNPs: pairwise tests not run"), file.path(outdir, "pairwise.json"))
    } else {
      out <- list(description = "pairwise categorical post-hoc output. combined[pair] = rows of pairwise.combined data.frame (SNP.locus = 1-based index into snps_clean). tests[pair][test] = get.sig.snps output on the pair's scores (corr_dat indexed by the sig snps, corr_sim by all simulated columns).",
                  pairs = nm(names(pw$pairwise.combined)),
                  combined = lapply(pw$pairwise.combined, function(df) list(columns = nm(colnames(df)), rows = `rownames<-`(df, NULL))),
                  tests = lapply(pw$pairwise.tests, function(tl) lapply(tl, function(g)
                    list(corr_dat = nm(g$corr.dat), corr_sim = nm(g$corr.sim), p_vals = nm(g$p.vals), sig_thresh = unname(g$sig.thresh),
                         sig_snps = nm(g$sig.snps), sig_snps_names = nm(g$sig.snps.names)))))
      write_json_auto(out, file.path(outdir, "pairwise.json"))
    }
  }
  invisible(list(snps_index = snps_index, combos = combos, big = big, tree_stages_match = ts$final_equals_treeWAS_dat_tree, json_roundtrip_exact = json_roundtrip_exact))
}

meta_json <- function(ctx, cmp, dumped) {
  res <- ctx$res; dat <- res$dat; inp <- ctx$inp; args <- ctx$args
  in_ids <- rownames(inp$snps); kept <- rownames(dat$snps)
  rem_ind <- setdiff(in_ids, kept)
  ind_reason <- vapply(rem_ind, function(i) {
    r <- c(if (is.na(inp$phen[i])) "missing_phenotype", if (all(is.na(inp$snps[i, ]))) "all_na_genotype_row")
    paste(r, collapse = "+")
  }, character(1))
  nk <- length(kept)
  nacnt <- colSums(is.na(inp$snps[kept, , drop = FALSE]))
  rem_loc <- setdiff(colnames(inp$snps), colnames(dat$snps))
  loc_reason <- ifelse(nacnt[rem_loc] == nk, "all_na", "gt_75pct_na")
  expect_rem <- names(nacnt)[nacnt == nk | nacnt > floor(nk * 0.75)]
  call_args <- dat$call[setdiff(names(dat$call), c("snps", "phen", "tree"))]
  call_args <- lapply(call_args, function(v) if (is.null(v)) NULL else if (is.atomic(v) && length(v) > 1) arr(v) else v)
  asr_calls <- lapply(ctx$cap$asr, function(a) list(
    var_kind = if (a$is_matrix) "snps (matrix)" else "phen (vector)",
    in_type = a$in_type[1], in_method = a$in_method[1], final_type = a$final_type, final_method = a$final_method))
  list(
    fixture = ctx$name, variant = ctx$variant,
    r_version = R.version.string,
    packages = pkg_versions(),
    treeWAS_git_commit = git_commit("vendor/treeWAS"),
    args_note = "Non-default arguments given by the generator are in 'args_given'; 'call_all_args' = every formal of treeWAS() as recorded in result$dat$call (snps/phen/tree omitted). plot.null.dist.pairs=FALSE only disables plotting.",
    args_given = c(COMMON_ARGS, args),
    call_all_args = call_args,
    seed = 1,
    phen_type_input = if (is.null(args$phen.type)) NULL else args$phen.type,
    phen_type_effective = effective_phen_type(inp$phen[kept], args$phen.type),
    phen_rec_method_passed_to_asr = { v <- Filter(function(a) !a$is_matrix, ctx$cap$asr); if (length(v)) v[[1]]$in_method[1] else NULL },
    asr_calls = asr_calls,
    n_tips_input = length(inp$tree$tip.label), n_tips_used = nk,
    n_loci_input = ncol(inp$snps), n_loci_used = ncol(dat$snps),
    n_snps_sim = ncol(dat$snps.sim), n_nodes = if (is.null(dat$snps.reconstruction)) NULL else nrow(dat$snps.reconstruction),
    input_tree_was_rooted = is.rooted(inp$tree), input_tree_is_binary = is.binary(inp$tree),
    input_tree_n_negative_edges = sum(inp$tree$edge.length < 0), input_tree_n_zero_edges = sum(inp$tree$edge.length == 0),
    individuals_removed = lapply(seq_along(rem_ind), function(i) list(id = rem_ind[i], reason = unname(ind_reason[i]))),
    loci_removed = lapply(seq_along(rem_loc), function(i) list(id = rem_loc[i], n_na = unname(nacnt[rem_loc[i]]), reason = unname(loc_reason[i]))),
    na_filter_threshold = list(n_rows_after_row_removal = nk, remove_if_na_count_gt = floor(nk * 3 / 4)),
    loci_removed_matches_recomputed_rule = setequal(rem_loc, expect_rem),
    warnings = arr(unique(ctx$warnings)),
    stdout_notices = arr(grep("@ [0-9]{4}-[0-9]{2}-[0-9]{2}", ctx$stdout, invert = TRUE, value = TRUE)),
    tree_stages_replication_matches_treeWAS = dumped$tree_stages_match,
    identical_plain_vs_instrumented = cmp$identical, compare_detail = cmp$detail,
    rng_before_treeWAS_call = sprintf("set.seed(%d) executed by the fixture generator immediately before treeWAS()", FX_PRE_SEED),
    n_unique_snps_patterns = max(dumped$snps_index),
    x_edge_processing_order_equals_snp_sim = identical(compute_x(reorder.phylo(dat$tree, "pruningwise")), ctx$cap$x),
    snp_sim_branch_max_n_mts_gt_l_edge = ctx$cap$branch_max_n_mts_gt_l_edge,
    scores_json_roundtrip_exact_via_jsonlite = dumped$json_roundtrip_exact,
    slim_variant = isTRUE(ctx$slim),
    snp_sim_n_redraw_iterations = length(ctx$cap$iters)
  )
}

# ---- orchestration ----------------------------------------------------------
# Returns the treeWAS result (invisibly).  On R error writes error.json and returns NULL.
run_and_dump <- function(name, variant, inp, args, outdir, verbose = TRUE, slim = FALSE) {
  if (verbose) cat(sprintf("== %s [%s]\n", name, variant)); flush.console()
  if (variant == "default") unlink(outdir, recursive = TRUE)   # no stale files (variants are regenerated afterwards)
  else unlink(outdir, recursive = TRUE)
  plain <- run_treewas_once(inp, args, instrument = FALSE)
  if (!is.null(plain$error)) {
    if (verbose) cat("   R ERROR (plain):", plain$error, "\n")
    write_json(list(fixture = name, variant = variant, r_version = R.version.string, packages = pkg_versions(),
                    args_given = c(COMMON_ARGS, args), error = plain$error, error_call = plain$error_call,
                    warnings = arr(unique(plain$warnings)),
                    stdout = arr(utils::tail(plain$stdout, 40)),
                    note = "treeWAS() raised this error; no stage dumps produced."),
               file.path(outdir, "error.json"))
    return(invisible(NULL))
  }
  .CAP$iters <- list(); .CAP$asr <- list()
  inst <- run_treewas_once(inp, args, instrument = TRUE)
  if (!is.null(inst$error)) stop("instrumented run failed but plain succeeded: ", inst$error)
  cmp <- compare_results(plain$res, inst$res)
  # also: snp.sim output (pre-mask) must reproduce the same masked matrix once NA positions are re-applied
  if (verbose) cat("   plain vs instrumented identical:", cmp$identical, sprintf("(%.1fs / %.1fs)\n", plain$seconds, inst$seconds))
  if (!cmp$identical) warning("plain and instrumented results differ for ", name, "/", variant, ": ", cmp$detail)
  cap <- as.list(.CAP)
  ctx <- list(name = name, variant = variant, inp = inp, args = args, res = inst$res, cap = cap,
              warnings = inst$warnings, stdout = inst$stdout, slim = slim, secs_plain = plain$seconds, secs_instr = inst$seconds)
  dumped <- dump_pipeline(outdir, ctx)
  meta <- meta_json(ctx, cmp, dumped)
  if (length(PATCHES)) meta$patches_applied <- arr(PATCHES)
  write_json(meta, file.path(outdir, "meta.json"))
  invisible(inst$res)
}
