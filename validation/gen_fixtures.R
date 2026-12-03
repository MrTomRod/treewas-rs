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

options(warn = 1, stringsAsFactors = FALSE, digits = 15)
pdf(NULL)   # treeWAS calls par(); avoid creating Rplots.pdf
suppressMessages({ library(treeWAS); library(ape); library(phangorn) })
for (f in c("io.R", "datasets.R", "instrument.R", "pipeline.R", "components.R")) source(file.path("validation", "R", f))

FIX <- file.path("crates", "treewas", "tests", "fixtures", "pipeline")
DS  <- file.path("validation", "datasets")
dir.create(FIX, recursive = TRUE, showWarnings = FALSE)
dir.create(FX_TMP, recursive = TRUE, showWarnings = FALSE)

want <- commandArgs(trailingOnly = TRUE)
selected <- function(n) length(want) == 0 || n %in% want

# name -> generator, default args, variants (list of list(name=, args=))
SPEC <- list(
  example = list(gen = gen_example, args = list(),
                 variants = list()),
  small_binary = list(gen = gen_small_binary, args = list(),
                      variants = list(list(name = "phen_ml", args = list(phen.reconstruction = "ML")),
                                      list(name = "snps_ml", args = list(snps.reconstruction = "ML", snps.sim.reconstruction = "ML")))),
  small_na = list(gen = gen_small_na, args = list(), variants = list()),
  unrooted_multi = list(gen = function() gen_unrooted_multi("full"), args = list(),
                        # phangorn::fitch() resolves multifurcations at random (multi2di): re-run with the n.subs actually used, passed explicitly
                        variants = list(list(name = "n_subs_user", args = function(res) list(n.subs = res$dat$n.subs)))),
  continuous = list(gen = gen_continuous, args = list(),
                    variants = list(list(name = "phen_ml", args = list(phen.reconstruction = "ML")),
                                    list(name = "phen_parsimony", args = list(phen.reconstruction = "parsimony")))),
  categorical = list(gen = gen_categorical, args = list(phen.type = "categorical"),
                     variants = list(list(name = "phen_ml", args = list(phen.type = "categorical", phen.reconstruction = "ML")))),
  discrete_numeric = list(gen = gen_discrete_numeric, args = list(phen.type = "discrete"), variants = list()),
  many_subs = list(gen = gen_many_subs, args = list(),
                   variants = list(list(name = "forced_nsubs",
                                        args = list(n.subs = c(`1` = 10, `2` = 10, `3` = 8, `5` = 6, `10` = 5, `22` = 4, `23` = 3, `25` = 2))))))

for (nm_ in names(SPEC)) {
  if (!selected(nm_)) next
  sp <- SPEC[[nm_]]
  d <- sp$gen()
  write_dataset(nm_, d)
  inp <- read_dataset_inputs(file.path(DS, nm_))
  # for the 'example' only: the canonical vignette call on the in-memory package objects
  res0 <- run_and_dump(nm_, "default", inp, sp$args, file.path(FIX, nm_))
  for (v in sp$variants) {
    va <- if (is.function(v$args)) v$args(res0) else v$args
    run_and_dump(nm_, v$name, inp, va, file.path(FIX, nm_, "variants", v$name))
  }
}

if (selected("components")) make_components(file.path(FIX, "_components"))
cat("DONE\n")
