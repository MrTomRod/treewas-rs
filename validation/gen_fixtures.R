# Golden-fixture generator for the treeWAS Rust port.
#
# Reproduce EVERYTHING with one command from the repository root:
#
#   podman run --rm -v "$PWD":/work:z -w /work treewas-ref Rscript validation/gen_fixtures.R
#
# (image built with:  podman build -t treewas-ref -f validation/Containerfile . )
# Optional: restrict to some fixtures, e.g.
#   ... Rscript validation/gen_fixtures.R small_binary small_na      (dataset names; "components" = _components only)
#
# Outputs: validation/datasets/<name>/{tree.nwk,snps.tsv,phen.tsv,dataset.json}   (inputs)
#          crates/treewas/tests/fixtures/pipeline/<name>/...                      (golden outputs)
#          crates/treewas/tests/fixtures/pipeline/_components/...                 (component fixtures)
# Format documentation: validation/FIXTURES.md.   Everything is deterministic (fixed seeds).
#
# REFERENCE-R fixtures: run the same script in the `treewas-reference` image (patched phangorn + treeWAS, see
# validation/patches/README.md and validation/README.md):
#
#   podman run --rm -v "$PWD":/work:z -w /work treewas-reference Rscript validation/gen_fixtures.R
#
# The script detects the reference image (/opt/reference-patches.txt), writes to
# crates/treewas/tests/fixtures/pipeline_reference/ (datasets and _components are not rewritten) and records the
# patch list with hashes as `patches_applied` in every meta.json.  The upstream fixtures (image `treewas-ref`)
# stay in crates/treewas/tests/fixtures/pipeline/.

options(warn = 1, stringsAsFactors = FALSE, digits = 15)
pdf(NULL)   # treeWAS calls par(); avoid creating Rplots.pdf
REFERENCE_FILE <- "/opt/reference-patches.txt"
PATCHES <- if (file.exists(REFERENCE_FILE)) readLines(REFERENCE_FILE) else character(0)
suppressMessages({ library(treeWAS); library(ape); library(phangorn) })
for (f in c("io.R", "datasets.R", "instrument.R", "pipeline.R", "components.R")) source(file.path("validation", "R", f))
if (length(PATCHES)) REF_R_DIR <- "/opt/treeWAS-reference/R"   # the instrumentation re-parses the PATCHED sources

FIX <- file.path("crates", "treewas", "tests", "fixtures", if (length(PATCHES)) "pipeline_reference" else "pipeline")
DS  <- file.path("validation", "datasets")
dir.create(FIX, recursive = TRUE, showWarnings = FALSE)
dir.create(FX_TMP, recursive = TRUE, showWarnings = FALSE)

want <- commandArgs(trailingOnly = TRUE)
selected <- function(n) length(want) == 0 || n %in% want

# name -> generator, default args, variants (list of list(name=, args=))
SPEC <- list(
  example = list(gen = gen_example, args = list(),
                 variants = list(list(name = "raw_columns", inp = function(inp0) {
                   # bundled matrix as is (20003 columns incl. complementary duplicates), no get.binary.snps
                   f <- file.path(DS, "example", "snps_raw.tsv.gz")
                   s <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA", colClasses = c(id = "character"))
                   m <- as.matrix(s[, -1, drop = FALSE]); rownames(m) <- s$id
                   list(snps = m, phen = inp0$phen, tree = inp0$tree) }, args = list(), slim = TRUE))),
  small_binary = list(gen = gen_small_binary, args = list(),
                      variants = list(list(name = "nsubs_single", args = list(n.subs = 3)),
                                      list(name = "phen_ml", args = list(phen.reconstruction = "ML")),
                                      list(name = "snps_ml", args = list(snps.reconstruction = "ML", snps.sim.reconstruction = "ML")))),
  small_na = list(gen = gen_small_na, args = list(), variants = list()),
  unrooted_multi = list(gen = function() gen_unrooted_multi("full"), args = list(),
                        # phangorn::fitch() resolves multifurcations at random (multi2di): re-run with the n.subs actually used, passed explicitly
                        variants = list(list(name = "n_subs_user", args = function(res) list(n.subs = res$dat$n.subs)))),
  continuous = list(gen = gen_continuous, args = list(),
                    variants = list(list(name = "ranked_input", inp = function(inp0) {
                                      p <- inp0$phen; p[] <- rank(p, ties.method = "average")   # as the vignette (phen.cont.rank)
                                      list(snps = inp0$snps, phen = p, tree = inp0$tree) }, args = list()),
                                    list(name = "phen_ml", args = list(phen.reconstruction = "ML")),
                                    list(name = "phen_parsimony", args = list(phen.reconstruction = "parsimony")))),
  categorical = list(gen = gen_categorical, args = list(phen.type = "categorical"),
                     variants = list(list(name = "terminal_only", args = list(phen.type = "categorical", test = "terminal")),list(name = "phen_ml", args = list(phen.type = "categorical", phen.reconstruction = "ML")),
                                 # non-numeric locus names: pairwise step silently finds no loci (as.numeric(names) -> NA)
                                 list(name = "named_loci", args = list(phen.type = "categorical"),
                                      inp = function(inp0) { m <- inp0$snps; colnames(m) <- sprintf("L%04d", seq_len(ncol(m))); list(snps = m, phen = inp0$phen, tree = inp0$tree) }))),
  discrete_numeric = list(gen = gen_discrete_numeric, args = list(phen.type = "discrete"), variants = list()),
  midpoint_order = list(gen = gen_midpoint_order, args = list(), variants = list()),
  same_na = list(gen = gen_same_na, args = list(), variants = list()),
  monomorphic_cat = list(gen = gen_monomorphic_cat, args = list(phen.type = "categorical"), variants = list()),
  multifurcating = list(gen = gen_multifurcating, args = list(), variants = list()),
  cat_one_sig = list(gen = gen_cat_one_sig, args = list(phen.type = "categorical"),
                     variants = list(list(name = "numeric_names", args = list(phen.type = "categorical"),
                                          inp = function(inp0) { m <- inp0$snps; colnames(m) <- as.character(seq_len(ncol(m))); list(snps = m, phen = inp0$phen, tree = inp0$tree) }))),
  single_locus = list(gen = gen_single_locus, args = list(n.snps.sim = 10),
                      variants = list(list(name = "ml", args = list(n.snps.sim = 10, snps.reconstruction = "ML", snps.sim.reconstruction = "ML")))),
  tiny4 = list(gen = function() gen_tiny(4), args = list(), variants = list()),
  tiny3 = list(gen = function() gen_tiny(3), args = list(), variants = list()),
  many_subs = list(gen = gen_many_subs, args = list(),
                   variants = list(list(name = "forced_nsubs",
                                        args = list(n.subs = c(`1` = 10, `2` = 10, `3` = 8, `5` = 6, `10` = 5, `22` = 4, `23` = 3, `25` = 2))))))

for (nm_ in names(SPEC)) {
  if (!selected(nm_)) next
  sp <- SPEC[[nm_]]
  d <- sp$gen()
  if (!length(PATCHES)) write_dataset(nm_, d)
  inp <- read_dataset_inputs(file.path(DS, nm_))
  # for the 'example' only: the canonical vignette call on the in-memory package objects
  res0 <- run_and_dump(nm_, "default", inp, sp$args, file.path(FIX, nm_))
  for (v in sp$variants) {
    va <- if (is.function(v$args)) v$args(res0) else v$args
    vi <- if (is.null(v$inp)) inp else v$inp(inp)
    run_and_dump(nm_, v$name, vi, va, file.path(FIX, nm_, "variants", v$name), slim = isTRUE(v$slim))
  }
}

# The canonical vignette call on the in-memory package objects (tree object has pruningwise order and NODE_ labels,
# which differ from ape::read.tree(tree.nwk) numbering) vs the file-based run used for the fixtures.
if (selected("example") && !length(PATCHES)) {
  e <- new.env(); data("snps", "phen", "tree", package = "treeWAS", envir = e)
  canon <- run_treewas_once(list(snps = get.binary.snps(e$snps), phen = e$phen, tree = e$tree), list())
  fileb <- run_treewas_once(read_dataset_inputs(file.path(DS, "example")), list())
  cmpf <- function(a, b) identical(unname(a), unname(b))
  tests <- c("terminal", "simultaneous", "subsequent")
  info <- list(description = "treeWAS(get.binary.snps(snps), phen, tree, seed=1) on the in-memory package objects (as in the vignette) vs the file-based run used by the fixtures (ape::read.tree(tree.nwk): different node numbering/edge order). Both preceded by set.seed(2024).",
               corr_dat_identical = sapply(tests, function(t) cmpf(canon$res[[t]]$corr.dat, fileb$res[[t]]$corr.dat)),
               corr_sim_identical = sapply(tests, function(t) cmpf(canon$res[[t]]$corr.sim, fileb$res[[t]]$corr.sim)),
               n_subs_identical = cmpf(canon$res$dat$n.subs, fileb$res$dat$n.subs),
               n_sig = lapply(setNames(tests, tests), function(t) list(object_run = if (is.data.frame(canon$res[[t]]$sig.snps)) nrow(canon$res[[t]]$sig.snps) else 0L,
                                                          file_run = if (is.data.frame(fileb$res[[t]]$sig.snps)) nrow(fileb$res[[t]]$sig.snps) else 0L)),
               combined_sig_identical = cmpf(canon$res$treeWAS.combined$treeWAS.combined, fileb$res$treeWAS.combined$treeWAS.combined),
               object_run_edge_order_equals_file_run = identical(canon$res$dat$tree$edge, fileb$res$dat$tree$edge),
               object_run_combined = arr(as.character(canon$res$treeWAS.combined$treeWAS.combined)),
               file_run_combined = arr(as.character(fileb$res$treeWAS.combined$treeWAS.combined)))
  write_json(info, file.path(FIX, "example", "canonical_object_run.json"))
}

if (selected("components") && !length(PATCHES)) make_components(file.path(FIX, "_components"))
cat("DONE\n")
