# Generate RNG fixtures: R's random streams for the Rust RRng port.
#
#   podman run --rm -v "$PWD":/work:z -w /work treewas-ref \
#       Rscript validation/gen_rng_fixtures.R
#
# Output: crates/treewas/tests/fixtures/rng/cases.json
# For each seed a list of operations is executed *sequentially on one stream*
# (so that state carried between calls, e.g. rpois tables, is exercised) and
# the results recorded.  Doubles are written as "%.17g" strings so that the
# Rust test can compare bit patterns; integer results are 1-based as in R.

suppressMessages(library(jsonlite))

fmt <- function(x) sprintf("%.17g", x)

# deterministic (non-RNG) weight vectors
w_mixed <- function(n) ((seq_len(n) * 7919) %% 97) + 1
w_ties <- function(n) rep(1, n)
w_zeros <- function(n) ifelse(seq_len(n) %% 3 == 0, 0, ((seq_len(n) * 31) %% 11) + 1)
w_skew <- function(n) 1 / seq_len(n)^2
w_two_level <- function(n) ifelse(seq_len(n) <= 150, 1, 1e-6) # n*p > 0.1 for only 150 entries
w_float <- function(n) sin(seq_len(n))^2 + 0.01

ops <- list(
  list(op = "runif", n = 5),
  list(op = "sample_int", n = 10, k = 10),
  list(op = "sample_int", n = 100, k = 7),
  list(op = "sample_int", n = 5, k = 1),
  list(op = "sample_int", n = 1, k = 1),
  list(op = "sample_int", n = 300, k = 2),
  list(op = "sample_bool", k = 20),
  list(op = "sample_bool", k = 1000),
  list(op = "sample_int_replace", n = 7, k = 15),
  list(op = "sample_int_replace", n = 100000, k = 6),
  list(op = "sample_int", n = 1e8, k = 5),            # hash algorithm
  list(op = "sample_int", n = 20000000, k = 1000),    # hash algorithm
  list(op = "sample_prob", n = 50, k = 7, replace = FALSE, w = "w_mixed"),
  list(op = "sample_prob", n = 50, k = 50, replace = FALSE, w = "w_mixed"),
  list(op = "sample_prob", n = 50, k = 10, replace = FALSE, w = "w_ties"),
  list(op = "sample_prob", n = 40, k = 8, replace = FALSE, w = "w_zeros"),
  list(op = "sample_prob", n = 120, k = 5, replace = FALSE, w = "w_float"),
  list(op = "sample_prob", n = 30, k = 12, replace = TRUE, w = "w_mixed"),
  list(op = "sample_prob", n = 30, k = 12, replace = TRUE, w = "w_ties"),
  list(op = "sample_prob", n = 30, k = 12, replace = TRUE, w = "w_zeros"),
  list(op = "sample_prob", n = 500, k = 20, replace = TRUE, w = "w_mixed"),   # Walker
  list(op = "sample_prob", n = 500, k = 20, replace = TRUE, w = "w_float"),   # Walker
  list(op = "sample_prob", n = 300, k = 20, replace = TRUE, w = "w_two_level"),# n>=200 but cumulative
  list(op = "sample_prob", n = 300, k = 20, replace = TRUE, w = "w_skew"),
  list(op = "runif", n = 1500),                         # crosses MT refills
  list(op = "rnorm", n = 6),
  list(op = "rexp", n = 6),
  list(op = "rpois", mu = 0.1, n = 30),
  list(op = "rpois", mu = 1, n = 200),
  list(op = "rpois", mu = 3.7, n = 100),
  list(op = "rpois", mu = 9.99, n = 100),
  list(op = "rpois", mu = 10, n = 100),
  list(op = "rpois", mu = 15.5, n = 100),
  list(op = "rpois", mu = 100, n = 100),
  list(op = "rpois", mu = 1000, n = 100),
  list(op = "rpois_alt", mus = c(1, 12, 1, 0.5, 30, 30, 2), n = 7),
  list(op = "rpois", mu = 1, n = 10000)
)

run_ops <- function(seed) {
  set.seed(seed)
  out <- list()
  for (o in ops) {
    res <- switch(o$op,
      runif = list(dbl = fmt(runif(o$n))),
      rnorm = list(dbl = fmt(rnorm(o$n))),
      rexp = list(dbl = fmt(rexp(o$n))),
      sample_int = list(int = sample.int(o$n, o$k)),
      sample_int_replace = list(int = sample.int(o$n, o$k, replace = TRUE)),
      sample_bool = list(bool = sample(c(TRUE, FALSE), o$k, replace = TRUE)),
      sample_prob = {
        w <- get(o$w)(o$n)
        o$prob <- fmt(w)
        list(int = sample.int(o$n, o$k, replace = o$replace, prob = w))
      },
      rpois = list(int = rpois(o$n, o$mu)),
      rpois_alt = list(int = unlist(lapply(o$mus, function(m) rpois(1, m))))
    )
    o$w <- NULL
    out[[length(out) + 1]] <- c(o, res)
  }
  list(seed = seed, ops = out)
}

seeds <- c(1L, 42L, 0L, -7L, 123456L, 2147483647L, -2147483647L, 20240601L)
cases <- lapply(seeds, run_ops)

# treeWAS-like pattern: root genotype + rpois, as in snp.sim
set.seed(7)
g <- sample(c(TRUE, FALSE), 2000, replace = TRUE)
n.mts <- rpois(n = 500, lambda = 1)
pattern <- list(seed = 7L, bool = g, rpois = n.mts)

dir.create("crates/treewas/tests/fixtures/rng", showWarnings = FALSE, recursive = TRUE)
writeLines(
  toJSON(list(cases = cases, snpsim_pattern = pattern), auto_unbox = TRUE, digits = NA),
  "crates/treewas/tests/fixtures/rng/cases.json"
)
cat("wrote", length(cases), "seeds;", R.version.string, "\n")
