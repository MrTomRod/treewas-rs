# Component-level fixtures (_components/): ASR (parsimony / ML / fastAnc) and R stats helpers
# on small hand-sized inputs, so that Rust building blocks can be unit-tested in isolation.
suppressMessages({ library(treeWAS); library(ape); library(phangorn); library(phytools) })

# all 0/1 (or 0/1/NA) patterns over k tips, as a k x P matrix (rows named by tips)
all_patterns <- function(k, levels = c(0, 1)) {
  g <- as.matrix(expand.grid(rep(list(levels), k), KEEP.OUT.ATTRS = FALSE))
  t(g)
}

mat_list <- function(m) lapply(seq_len(ncol(m)), function(j) arr(unname(m[, j])))   # per-pattern tip vectors

phydat_dump <- function(tree, pat, levels, ambiguity_na = FALSE) {
  rownames(pat) <- tree$tip.label
  ph <- if (ambiguity_na) as.phyDat(pat, type = "USER", levels = levels, ambiguity = NA)
        else as.phyDat(pat, type = "USER", levels = levels)
  list(phydat = ph, index = attr(ph, "index"), nr = attr(ph, "nr"))
}

# pace() raw output expanded back to every ORIGINAL pattern (via the phyDat index):
# result[[node]] = P x n_levels matrix
pace_dump <- function(tree, pat, levels, type) {
  pd <- phydat_dump(tree, pat, levels)
  pa <- phangorn::pace(tree, pd$phydat, type = type)
  nodes <- lapply(seq_along(pa), function(i) { m <- pa[[i]][pd$index, , drop = FALSE]; unname(m) })
  list(index = nm(pd$index), n_unique = pd$nr, n_nodes = length(pa), n_levels = ncol(pa[[1]]),
       # acctran[[i]][p] = vector over levels, for node i (1-based ape node id; tips first)
       nodes = lapply(nodes, function(m) lapply(seq_len(nrow(m)), function(p) arr(m[p, ]))))
}

asr_parsimony_case <- function(name, newick, patterns, levels, note = NULL) {
  tree <- read.tree(text = newick)
  tree <- reorder.phylo(tree, "pruningwise")      # what treeWAS passes
  pat <- patterns; rownames(pat) <- tree$tip.label
  # tip order of the patterns = tree$tip.label order (as in treeWAS after re-alignment)
  has_na <- anyNA(pat)
  lv <- levels
  res <- list(name = name, newick = newick, note = note,
              tree = list(edge = tree$edge, edge_length = nm(tree$edge.length), tip_label = nm(tree$tip.label),
                          Nnode = tree$Nnode, is_binary = is.binary(tree), order = attr(tree, "order")),
              levels = lapply(lv, function(v) if (is.na(v)) NULL else v),
              levels_note = "levels passed to as.phyDat(type='USER'); NA (null) is a THIRD state when present (get.ancestral.pars uses sort(unique(x), na.last=TRUE))",
              n_patterns = ncol(pat), patterns = mat_list(pat))
  # pace outputs
  res$pace_acctran <- pace_dump(tree, pat, lv, "ACCTRAN")
  res$pace_mpr <- pace_dump(tree, pat, lv, "MPR")
  # treeWAS-level conversion (get.ancestral.pars) of the same patterns (binary snps only: matrix input)
  gp <- suppressWarnings(treeWAS::get.ancestral.pars(var = `storage.mode<-`(`rownames<-`(pat, tree$tip.label), "double"),
                                                     tree = tree, unique.cols = FALSE))
  res$get_ancestral_pars <- list(
    description = "get.ancestral.pars(var = patterns (0/1/NA matrix), tree): rows = nodes 1..n+Nnode (tips then internal), cols = patterns, entries 0/1/NA (logical -> 1/0). For binary patterns w/o NA this is 'state of the ACCTRAN set at column 2 (state 1)'; NA appears when the NA state is in the ACCTRAN set alone.",
    value = lapply(seq_len(ncol(gp)), function(j) arr(as.integer(gp[, j]))),   # per pattern: vector over nodes
    node_names = nm(rownames(gp)), class = class(gp[1, 1]))
  # Fitch parsimony scores
  fit_amb <- { x <- as.phyDat(`rownames<-`(pat, tree$tip.label), type = "USER", levels = c(0, 1), ambiguity = NA); idx <- attr(x, "index"); list(score = phangorn::fitch(tree, x, site = "site")[idx], note = "as in get.fitch.n.mts: levels c(0,1), ambiguity=NA (NA = missing/ambiguous, free)") }
  res$fitch_site_na_as_ambiguity <- list(score = nm(fit_amb$score), note = fit_amb$note,
                                         same_via_treeWAS = identical(as.numeric(fit_amb$score), as.numeric(treeWAS::get.fitch.n.mts(x = `rownames<-`(pat, tree$tip.label), tree = tree))))
  if (has_na) {
    xl <- as.phyDat(`rownames<-`(pat, tree$tip.label), type = "USER", levels = lv)
    idx <- attr(xl, "index")
    res$fitch_site_na_as_third_level <- list(score = nm(phangorn::fitch(tree, xl, site = "site")[idx]),
                                             note = "levels c(0,1,NA) as used by get.ancestral.pars: NA is a third state")
  }
  res
}

make_asr_parsimony <- function(outdir) {
  cases <- list()
  nw5 <- "((a:1,b:1.5):0.5,(c:2,(d:1,e:1):1):0.3);"
  nw6m <- "((a:1,b:1):1,(c:1,d:1):1,(e:1,f:1):1);"            # trifurcation at the root
  nw7m <- "(((a:1,b:1,c:1):1,(d:1,e:1):1):1,(f:1,g:1):2);"    # internal multifurcation
  nw8 <- "((((a:1,b:1):1,c:2):1,(d:1,e:1):2):1,((f:1,g:1):1,h:2):2);"
  cases[[1]] <- asr_parsimony_case("binary5_all_binary", nw5, all_patterns(5), c(0, 1))
  cases[[2]] <- asr_parsimony_case("binary5_with_NA_third_level", nw5, all_patterns(5, c(0, 1, NA)), c(0, 1, NA),
                                   "all 3^5 patterns over {0,1,NA}")
  cases[[3]] <- asr_parsimony_case("trifurcating_root6", nw6m, all_patterns(6), c(0, 1))
  set.seed(6)
  p6na <- all_patterns(6, c(0, 1, NA))[, sample(729, 300)]
  cases[[4]] <- asr_parsimony_case("trifurcating_root6_with_NA", nw6m, p6na, c(0, 1, NA), "300 random patterns out of 3^6")
  cases[[5]] <- asr_parsimony_case("internal_multifurcation7", nw7m, all_patterns(7), c(0, 1))
  cases[[6]] <- asr_parsimony_case("binary8", nw8, all_patterns(8), c(0, 1))
  p8na <- { set.seed(8); all_patterns(8, c(0, 1, NA))[, sample(3^8, 400)] }
  cases[[7]] <- asr_parsimony_case("binary8_with_NA", nw8, p8na, c(0, 1, NA), "400 random patterns out of 3^8")
  write_json_auto(list(description = "pace(type='ACCTRAN'/'MPR') raw output and treeWAS get.ancestral.pars on every pattern; fitch(site='site'). Node order: ape ids (tips 1..n, internal n+1..). Trees are reorder.phylo(pruningwise) of the given Newick (tip.label order = column order of patterns). phangorn pace returns a phyDat list of per-node P x levels 0/1 (ACCTRAN) or probabilities (MPR) matrices; they are expanded here to all original patterns via the phyDat index.",
                       phangorn_version = as.character(packageVersion("phangorn")),
                       cases = cases), file.path(outdir, "asr_parsimony.json"), limit = 1e9)
  # phen (vector) parsimony: get.ancestral.pars on vectors incl. 3+ levels with ties -> NA
  tree <- reorder.phylo(read.tree(text = nw8), "pruningwise")
  vecs <- list(binary_a = c(0, 0, 1, 1, 0, 1, 1, 0), binary_b = c(1, 1, 1, 0, 0, 0, 0, 1),
               three_levels = c(1, 2, 3, 3, 1, 2, 2, 1), four_levels = c(1, 2, 3, 4, 1, 2, 3, 4),
               three_levels_b = c(1, 1, 2, 2, 3, 3, 1, 3))
  pv <- lapply(vecs, function(v) {
    names(v) <- tree$tip.label
    r <- suppressWarnings(treeWAS::get.ancestral.pars(var = v, tree = tree))
    list(tips = nm(v), rec = nm(r), rec_names = nm(names(r)),
         note = "phen.rec from get.ancestral.pars(vector); NA = tie / no single level in the ACCTRAN set (non-binary case)")
  })
  write_json(list(description = "get.ancestral.pars on phenotype vectors (tree: binary8 of asr_parsimony.json)",
                  newick = nw8, tree_edge = tree$edge, cases = pv), file.path(outdir, "asr_parsimony_phen.json"))
}

# ---- (b) fastAnc -----------------------------------------------------------------
make_fastanc <- function(outdir) {
  specs <- list(
    list(name = "binary6", nw = "(((a:0.5,b:0.7):0.4,c:1.1):0.3,((d:0.6,e:0.2):0.5,f:0.9):0.35);", x = c(a = 1.2, b = 0.8, c = 2.5, d = -0.3, e = 0.1, f = 1.7)),
    list(name = "binary8", nw = "((((a:1,b:1):1,c:2):1,(d:1,e:1):2):1,((f:1,g:1):1,h:2):2);", x = c(a = 0.1, b = 0.3, c = 0.9, d = -1.2, e = -0.9, f = 2.2, g = 2.0, h = 1.5)),
    list(name = "binary5_zero_edge_replaced_by_1e-10", nw = "((a:1,b:1.5):1e-10,(c:2,(d:1,e:1):1):0.3);", x = c(a = 5, b = 5.5, c = 7, d = 6.1, e = 6.3),
         note = "asr() replaces edge lengths <= 0 by 1e-10 before fastAnc in the ML branch"))
  out <- lapply(specs, function(s) {
    tr <- reorder.phylo(read.tree(text = s$nw), "pruningwise")
    x <- s$x[tr$tip.label]
    f <- phytools::fastAnc(tr, x)
    fc <- phytools::fastAnc(tr, x, vars = TRUE, CI = TRUE)
    # asr(): the values treeWAS actually uses
    rec <- treeWAS::asr(var = x, tree = tr, type = "ML", method = "continuous")
    list(name = s$name, note = s$note, newick = s$nw, tree = list(edge = tr$edge, edge_length = nm(tr$edge.length), tip_label = nm(tr$tip.label)),
         x = nm(x), node_ids = nm(as.integer(names(f))), ace = nm(f),
         ci_var = nm(fc$var), ci95_lower = nm(fc$CI95[, 1]), ci95_upper = nm(fc$CI95[, 2]),
         asr_continuous_all_nodes = nm(rec), asr_names = nm(names(rec)))
  })
  write_json(list(description = "phytools::fastAnc(tree, x) (ape node ids n+1..), and treeWAS asr(type='ML', method='continuous') = c(tip values, fastAnc).",
                  phytools_version = as.character(packageVersion("phytools")), cases = out), file.path(outdir, "fastanc.json"))
}

# ---- (c) pml / ancestral.pml ------------------------------------------------------
pml_case <- function(name, nw, pat, levels, note = NULL, seed = 1) {
  tree <- reorder.phylo(read.tree(text = nw), "pruningwise")
  pat <- pat[tree$tip.label, , drop = FALSE]
  ph <- as.phyDat(pat, type = "USER", levels = levels)
  idx <- attr(ph, "index")
  set.seed(seed)
  fit <- phangorn::pml(tree, ph)                 # exactly what treeWAS does: defaults, nothing optimised
  set.seed(seed)
  hard <- phangorn::ancestral.pml(fit, type = "ml", return = "phyDat")
  set.seed(seed)
  prob <- phangorn::ancestral.pml(fit, type = "ml", return = "prob")
  hardm <- do.call(rbind, hard[seq_along(hard)])
  probm <- lapply(seq_along(prob), function(i) unname(prob[[i]]))
  # treeWAS asr() result (matrix var) - for binary data without NA; logical matrix nodes x patterns
  set.seed(seed)
  asr_out <- if (length(levels) == 2 && !anyNA(levels)) treeWAS::asr(var = `storage.mode<-`(pat, "logical") == TRUE, tree = tree, type = "ML", method = "discrete", unique.cols = FALSE) else NULL
  list(name = name, note = note, newick = nw, seed_before_each_call = seed,
       tree_edge = tree$edge, edge_length = nm(tree$edge.length), tip_label = nm(tree$tip.label), is_binary_tree = is.binary(tree),
       levels = lapply(levels, function(v) if (is.na(v)) NULL else v), patterns = mat_list(pat),
       phydat_index = nm(idx), phydat_nr = attr(ph, "nr"),
       pml = list(bf = nm(fit$bf), Q = nm(fit$Q), rate = fit$rate, inv = fit$inv, k = fit$k, shape = fit$shape, model = fit$model,
                  site_rate = fit$site.rate, logLik = fit$logLik, siteLik_unique_patterns = nm(fit$siteLik),
                  tree_used_edge = fit$tree$edge, tree_used_edge_length = nm(fit$tree$edge.length), tree_used_n_internal = fit$tree$Nnode,
                  tree_used_is_binary = is.binary(fit$tree), g = nm(unlist(fit$g)), w = nm(fit$w)),
       ancestral_ml_return_phyDat = list(
         description = "ancestral.pml(fit, type='ml', return='phyDat') rbind-ed: row = node (tips 1..n, then internal), cols = unique patterns (phyDat order); values = 1-based index into `levels` (hard ML states; ties broken by max.col(ties.method='random') using R's RNG)",
         states = lapply(seq_len(nrow(hardm)), function(i) arr(as.integer(hardm[i, ]))), row_names = nm(rownames(hardm))),
       ancestral_ml_return_prob = list(
         description = "ancestral.pml(type='ml', return='prob'): per node (same order) a [unique patterns x levels] matrix; for tips these are the 0/1 data; for internal nodes the normalised conditional likelihoods (no bf prior for type 'ml')",
         nodes = lapply(probm, function(m) lapply(seq_len(nrow(m)), function(p) arr(m[p, ])))),
       treeWAS_asr_ml_matrix = if (is.null(asr_out)) NULL else list(
         description = "treeWAS::asr(var, tree, type='ML', method='discrete', unique.cols=FALSE) on the logical pattern matrix: nodes x ORIGINAL patterns (1/0)",
         value = lapply(seq_len(ncol(asr_out)), function(j) arr(as.integer(asr_out[, j]))), node_names = nm(rownames(asr_out))))
}

make_pml <- function(outdir) {
  nw6 <- "(((a:0.5,b:0.7):0.4,c:1.1):0.3,((d:0.6,e:0.2):0.5,f:0.9):0.35);"
  nw4sym <- "((a:1,b:1):1,(c:1,d:1):1);"
  nw5 <- "((a:1,b:1.5):0.5,(c:2,(d:1,e:1):1):0.3);"
  nw6m <- "((a:1,b:1):1,(c:1,d:1):1,(e:1,f:1):1);"
  b6 <- cbind(c(0, 0, 0, 1, 1, 1), c(0, 1, 0, 1, 0, 1), c(1, 1, 1, 1, 0, 0), c(0, 0, 1, 0, 0, 0), c(1, 0, 0, 0, 0, 1))
  tri <- cbind(c(1, 1, 2, 2, 3, 3), c(1, 2, 3, 1, 2, 3), c(3, 3, 3, 1, 1, 2), c(1, 1, 1, 2, 2, 2))
  na4 <- cbind(c(0, 0, 1, 1, 1), c(0, 1, NA, 1, 1), c(NA, NA, 0, 0, 1), c(0, 0, 1, 1, 0))
  cases <- list(
    pml_case("binary6", nw6, `rownames<-`(b6, c("a", "b", "c", "d", "e", "f")), c(0, 1)),
    pml_case("binary4_symmetric_root_tie", nw4sym, `rownames<-`(cbind(c(0, 0, 1, 1), c(0, 1, 0, 1), c(1, 1, 0, 0)), c("a", "b", "c", "d")), c(0, 1),
             "patterns 1 and 3 give exactly tied root probabilities (0.5/0.5) -> max.col random tie break; see seed_before_each_call"),
    pml_case("binary4_symmetric_root_tie_seed2", nw4sym, `rownames<-`(cbind(c(0, 0, 1, 1), c(0, 1, 0, 1), c(1, 1, 0, 0)), c("a", "b", "c", "d")), c(0, 1),
             "same as above with seed 2 to show tie-breaking differs", seed = 2),
    pml_case("three_levels6", nw6, `rownames<-`(tri, c("a", "b", "c", "d", "e", "f")), c(1, 2, 3), "3-level character (categorical phen ML)"),
    pml_case("binary5_with_NA_third_level", nw5, `rownames<-`(na4, c("a", "b", "c", "d", "e")), c(0, 1, NA), "NA as third level (as asr() does for snps with NA)"),
    pml_case("trifurcating_root6", nw6m, `rownames<-`(b6, c("a", "b", "c", "d", "e", "f")), c(0, 1),
             "root with 3 children: ape::is.binary() is TRUE for this (unrooted-binary convention), so no multi2di"),
    pml_case("internal_multifurcation7", "(((a:1,b:1,c:1):1,(d:1,e:1):1):1,(f:1,g:1):2);",
             `rownames<-`(rbind(c(0, 1, 1), c(0, 1, 0), c(1, 1, 0), c(1, 0, 1), c(0, 0, 1), c(1, 0, 0), c(1, 1, 1)), c("a", "b", "c", "d", "e", "f", "g")), c(0, 1),
             "real internal multifurcation: check tree_used_* to see how pml() handles a non-binary tree (multi2di is random)"))
  write_json_auto(list(description = "phangorn::pml(tree, data) with DEFAULTS (as treeWAS asr(type='ML', method='discrete') does; nothing is optimised: bf equal, Q = all 1, rate 1, k=1, inv=0, model NULL) followed by ancestral.pml(type='ml').",
                       phangorn_version = as.character(packageVersion("phangorn")), cases = cases),
                  file.path(outdir, "pml_ml.json"), limit = 1e9)
}

# ---- (d) R stats helpers -------------------------------------------------------------
catch <- function(expr) {
  w <- character()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) structure(list(error = conditionMessage(e)), class = "err")),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  list(value = v, warnings = unique(w))
}

make_stats <- function(outdir) {
  set.seed(7)
  xs <- list(n1 = 3.5, n2 = c(0.2, 0.8), n5 = c(0.5, 0.1, 0.9, 0.3, 0.3),
             n20_ties = round(runif(20), 1), n101 = round(abs(rnorm(101)), 4),
             n300_abs = abs(round(rnorm(300, 0, 0.2), 6)), n1000 = round(runif(1000), 3))
  probs <- c(0, 1e-5, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1 - 0.01 / 300, 1 - 0.01 / 3000, 1 - 3.3e-5, 1)
  quant <- lapply(names(xs), function(n) list(name = n, x = nm(xs[[n]]), probs = nm(probs),
                                              type7 = nm(unname(quantile(xs[[n]], probs = probs))),
                                              type7_default_names = nm(names(quantile(xs[[n]], probs = probs)))))
  # ecdf & p-values as .get.p.vals
  ecd <- lapply(c("n5", "n20_ties", "n300_abs"), function(n) {
    x <- xs[[n]]; q <- c(-1, 0, x[1], x[2], mean(x), max(x), max(x) + 1, sort(x)[length(x) %/% 2])
    list(name = n, x = nm(x), q = nm(q), ecdf = nm(ecdf(x)(q)), one_minus_ecdf = nm(1 - ecdf(x)(q)),
         get_p_vals_fisherFALSE = nm(treeWAS:::.get.p.vals(corr.sim = x, corr.dat = q, fisher.test = FALSE)),
         get_p_vals_self_fisherTRUE = nm(treeWAS:::.get.p.vals(x, NULL, TRUE)))
  })
  # density
  dens <- lapply(c("n20_ties", "n101", "n300_abs"), function(n) {
    d <- density(xs[[n]])
    qq <- c(0, 0.01, 0.5, 0.99, 1 - 0.01 / 300, 1 - 3.3e-5, 1)
    list(name = n, x = nm(xs[[n]]), bw = d$bw, n = d$n, call_note = "density(x) with defaults (gaussian, bw.nrd0, n=512, cut=3)",
         grid_x = nm(d$x), grid_y = nm(d$y), probs = nm(qq), quantile_of_grid_x = nm(unname(quantile(d$x, probs = qq))),
         bw_nrd0 = bw.nrd0(xs[[n]]))
  })
  # p.adjust
  ps <- list(sorted_desc = sort(c(0.9, 0.5, 0.2, 0.01, 0.5, 0.7, 0.3, 1.0), decreasing = TRUE), ecdf_like = sort(ecdf(xs$n20_ties)(xs$n20_ties), decreasing = TRUE))
  padj <- lapply(names(ps), function(n) { p <- ps[[n]]
    list(name = n, p = nm(p), fdr_n_len = nm(p.adjust(p, "fdr", n = length(p))), fdr_n_3len = nm(p.adjust(p, "fdr", n = 3 * length(p))),
         bonf_n_len = nm(p.adjust(p, "bonferroni", n = length(p)))) })
  # chisq
  tabs <- list(
    list(name = "3x2", x = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 1, 2), y = c(0, 0, 1, 1, 1, 0, 0, 1, 1, 1, 0, 1)),
    list(name = "2x2", x = c(1, 1, 1, 1, 2, 2, 2, 2, 1, 2), y = c(0, 0, 0, 1, 1, 1, 1, 0, 1, 0)),
    list(name = "4x2", x = c(1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4, 1, 1), y = c(0, 0, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 1)),
    list(name = "y_single_level", x = c(1, 1, 2, 2, 3, 3), y = c(1, 1, 1, 1, 1, 1)),
    list(name = "x_single_level", x = c(2, 2, 2, 2, 2, 2), y = c(0, 1, 0, 1, 1, 0)),
    list(name = "perfect_assoc", x = c(1, 1, 2, 2, 3, 3), y = c(0, 0, 1, 1, 0, 0)),
    list(name = "y_with_NA", x = c(1, 1, 2, 2, 3, 3, 3, 1), y = c(0, NA, 1, 1, 0, 0, NA, 1)),
    list(name = "x_with_NA", x = c(1, NA, 2, 2, 3, 3, 3, 1), y = c(0, 1, 1, 0, 0, 0, 1, 1)),
    list(name = "all_NA_y", x = c(1, 2, 3), y = c(NA, NA, NA)))
  chis <- lapply(tabs, function(t) {
    r <- catch(chisq.test(x = t$x, y = t$y, correct = FALSE))
    st <- if (inherits(r$value, "err")) NULL else r$value
    sc <- catch(suppressWarnings(sqrt(chisq.test(x = t$x, y = t$y, correct = FALSE)$statistic / length(t$x))))
    list(name = t$name, x = nm(t$x), y = nm(t$y),
         statistic = if (is.null(st)) NULL else unname(st$statistic), parameter_df = if (is.null(st)) NULL else unname(st$parameter),
         p_value = if (is.null(st)) NULL else st$p.value, warnings = nm(r$warnings),
         error = if (inherits(r$value, "err")) r$value$error else NULL,
         terminal_test_score = if (inherits(sc$value, "err")) NULL else unname(sc$value),
         terminal_test_score_note = "sqrt(statistic / length(x)) as in terminal.test (categorical), warnings suppressed there; length(x) counts NAs")
  })
  # rescale
  rsc <- lapply(list(c(1, 2, 3, 4), c(2, 2, 2), c(-3, 0, 5), c(1, NA, 3), c(0.5, 1, 1.5, 100), c(1, 2)), function(v)
    list(x = nm(v), rescale_0_1 = nm(scales::rescale(v, to = c(0, 1)))))
  # combn pairs as used in simultaneous.test / pairwise tests
  pr <- lapply(list(c(2, 1, 3), c(3, 1, 2, 4, 2, 1), c(1, 2, 3, 4)), function(v) {
    u <- unique(v[!is.na(v)]); p <- t(combn(u, m = 2))
    list(vector = nm(v), unique_in_appearance_order = nm(u), pairs = p, names = nm(sapply(seq_len(nrow(p)), function(i) paste0(p[i, ], collapse = "_"))))
  })
  # max.col tie behaviour (used inside ancestral.pml 'ml')
  mc <- lapply(c(1, 2, 3), function(s) { set.seed(s); m <- matrix(c(0.5, 0.5, 0.2, 0.8, 0.5, 0.5, 0.3, 0.3, 0.3), ncol = 3, byrow = TRUE)
    list(seed = s, matrix = lapply(1:nrow(m), function(i) arr(m[i, ])), max_col = nm(max.col(m))) })
  write_json_auto(list(description = "R stats helper fixtures. All doubles full precision.",
                       R_version = R.version.string, quantile = quant, ecdf = ecd, density = dens, p_adjust = padj,
                       chisq = chis, rescale = rsc, combn_pairs = pr, max_col_ties = mc),
                  file.path(outdir, "stats_helpers.json"), limit = 1e9)
}

make_quirks <- function(outdir) {
  # Q1: categorical terminal test with a monomorphic real SNP column
  d <- read_dataset_inputs(file.path("validation", "datasets", "categorical"))
  snps <- cbind(d$snps, const0 = 0L)
  msgs <- character()
  r <- tryCatch(withCallingHandlers({ capture.output(treeWAS::treeWAS(snps, d$phen, d$tree, phen.type = "categorical", seed = 1, plot.tree = FALSE,
                                                 plot.manhattan = FALSE, plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)); "no error" },
                warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") }),
                error = function(e) paste("ERROR:", conditionMessage(e)))
  q1 <- list(description = "treeWAS(categorical dataset + one all-0 column, phen.type='categorical')", outcome = r, warnings = nm(unique(msgs)))
  # Q2: same with binary phen: monomorphic locus
  d2 <- read_dataset_inputs(file.path("validation", "datasets", "small_binary"))
  snps2 <- cbind(d2$snps, const0 = 0L)
  w2 <- character()
  r2 <- tryCatch({ withCallingHandlers({ o <- NULL; capture.output(o <- treeWAS::treeWAS(snps2, d2$phen, d2$tree, seed = 1, plot.tree = FALSE, plot.manhattan = FALSE,
                                                 plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)); "ok" },
                  warning = function(w) { w2 <<- c(w2, conditionMessage(w)); invokeRestart("muffleWarning") }) },
                error = function(e) paste("ERROR:", conditionMessage(e)))
  q2 <- list(description = "treeWAS(small_binary + one all-0 column)", outcome = r2, warnings = nm(unique(w2)),
             terminal_score_of_const_column = if (is.character(r2) && r2 == "ok") unname(o$terminal$corr.dat["const0"]) else NULL,
             p_value_of_const_column = if (is.character(r2) && r2 == "ok") unname(o$terminal$p.vals["const0"]) else NULL)
  # Q4: every column has exactly one NA -> sapply(...which(is.na(snps[,e]))) simplifies to a vector, not a list
  snps4 <- d2$snps; set.seed(4)
  for (j in seq_len(ncol(snps4))) snps4[sample(nrow(snps4), 2), j] <- NA   # exactly TWO NAs per locus
  w4 <- character(); o4 <- NULL
  r4 <- tryCatch(withCallingHandlers({ capture.output(o4 <- treeWAS::treeWAS(snps4, d2$phen, d2$tree, seed = 1, plot.tree = FALSE, plot.manhattan = FALSE,
                                                 plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)); "ok" },
                 warning = function(w) { w4 <<- c(w4, conditionMessage(w)); invokeRestart("muffleWarning") }),
                 error = function(e) paste("ERROR:", conditionMessage(e)))
  q4 <- list(description = "small_binary with exactly TWO NAs in EVERY locus (equal NA counts k=2: NA.tab <- sapply(..., which(is.na(.))) becomes a matrix, then rep()/[[e]] indexing of NA.tab in the sim NA-masking step)",
             outcome = r4, warnings = nm(unique(w4)),
             n_cols_sim = if (!is.null(o4)) ncol(o4$dat$snps.sim) else NULL,
             n_NA_in_snps_sim = if (!is.null(o4)) sum(is.na(o4$dat$snps.sim)) else NULL,
             expected_NA_in_snps_sim_if_pattern_recycled = if (!is.null(o4)) 2 * ncol(o4$dat$snps.sim) else NULL,
             n_sim_columns_whose_NA_rows_match_the_real_locus_pattern = if (!is.null(o4)) { ss <- o4$dat$snps.sim; rs <- o4$dat$snps; sum(sapply(seq_len(ncol(ss)), function(j) identical(which(is.na(ss[, j])), which(is.na(rs[, (j - 1) %% ncol(rs) + 1]))))) } else NULL,
             n_NA_per_sim_column_table = if (!is.null(o4)) as.list(table(colSums(is.na(o4$dat$snps.sim)))) else NULL)
  # Q3: ape / phangorn deprecations seen when calling the functions treeWAS uses
  dep <- character()
  withCallingHandlers({
    tree <- read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);"); ph <- as.phyDat(matrix(c(0,0,1,1), 4, dimnames = list(letters[1:4], NULL)), type = "USER", levels = c(0, 1))
    invisible(phangorn::pace(tree, ph, type = "ACCTRAN")); invisible(phangorn::ancestral.pml(phangorn::pml(tree, ph), type = "ml", return = "phyDat"))
    invisible(phangorn::midpoint(tree)); invisible(phangorn::fitch(tree, ph, site = "site"))
  }, warning = function(w) { dep <<- c(dep, conditionMessage(w)); invokeRestart("muffleWarning") })
  write_json(list(description = "Behaviours of the installed stack that matter for porting", categorical_monomorphic = q1, binary_monomorphic = q2, equal_na_counts_in_every_column = q4,
                  deprecation_warnings_from_phangorn_calls = nm(unique(dep))), file.path(outdir, "quirks.json"))
}

make_components <- function(outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  cat("components: asr parsimony\n"); make_asr_parsimony(outdir)
  cat("components: fastAnc\n"); make_fastanc(outdir)
  cat("components: pml\n"); make_pml(outdir)
  cat("components: stats\n"); make_stats(outdir)
  cat("components: quirks\n"); make_quirks(outdir)
}
