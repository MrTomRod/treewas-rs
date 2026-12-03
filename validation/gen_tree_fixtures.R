# Generate tree fixtures: ape/phangorn reference results for the Rust Tree port.
#
# Run from the repository root:
#   podman run --rm -v "$PWD":/work:z -w /work treewas-ref \
#       Rscript validation/gen_tree_fixtures.R
#
# Output: crates/treewas/tests/fixtures/tree/cases.json
# Each case has the input Newick string and, for the stages
#   read   = read.tree(text)
#   prun   = reorder.phylo(read, "pruningwise")
#   prep   = treeWAS preprocessing: prun, then midpoint() if !is.rooted()
#   prep_prun = reorder.phylo(prep, "pruningwise") (what snp.sim/asr/tests see)
#   drops  = drop.tip(prep, labels)   for several label subsets
# the (1-based, R) edge matrix, edge.length, tip.label, node.label, root.edge
# and attr(, "order").

suppressMessages({
  library(ape)
  library(phangorn)
  library(treeWAS)
  library(jsonlite)
})
set.seed(20240601)

dump_tree <- function(t) {
  if (is.null(t)) return(NULL)
  list(
    edge = unname(split(t$edge, row(t$edge))),
    edge_length = as.numeric(t$edge.length),
    tip_label = t$tip.label,
    node_label = if (is.null(t$node.label)) NULL else ifelse(is.na(t$node.label), "NA", t$node.label),
    root_edge = if (is.null(t$root.edge)) NULL else t$root.edge,
    order = if (is.null(attr(t, "order"))) NULL else attr(t, "order"),
    n_node = t$Nnode
  )
}

nw <- function(t) write.tree(t, digits = 15)

make_case <- function(name, newick, ndrops = 4) {
  t <- read.tree(text = newick)
  stopifnot(inherits(t, "phylo"))
  prun <- reorder.phylo(t, "pruningwise")
  prep <- prun
  midpointed <- FALSE
  if (!is.rooted(prep)) {
    prep <- midpoint(prep)
    midpointed <- TRUE
  }
  n <- length(t$tip.label)
  drops <- list()
  if (n >= 5) {
    for (k in seq_len(ndrops)) {
      m <- sample(1:(n - 2), 1)
      m <- min(m, max(1, n %/% 2))
      lab <- sample(t$tip.label, m)
      d <- tryCatch(drop.tip(prep, lab), error = function(e) NULL)
      if (!is.null(d) && length(d$tip.label) >= 2) {
        drops[[length(drops) + 1]] <- list(labels = lab, result = dump_tree(d))
      }
    }
  }
  list(name = name, newick = newick, midpointed = midpointed,
       is_rooted = is.rooted(prun),
       read = dump_tree(t), prun = dump_tree(prun), prep = dump_tree(prep),
       prep_prun = dump_tree(reorder.phylo(prep, "pruningwise")),
       drops = drops)
}

cases <- list()
add <- function(name, newick, ...) cases[[length(cases) + 1]] <<- make_case(name, newick, ...)

# --- hand written ----------------------------------------------------------
add("binary_rooted", "((a:1,b:2):3,(c:4,d:5):6);")
add("unrooted_trifurcation", "(a:1,b:1,(c:1,d:3):1);")
add("unrooted_trifurcation_labels", "(a:1,b:1,((c:1,d:3)90:1,(e:1,f:2)n2:1)80:1);")
add("unrooted_labels_text", "(a:1,b:1,((c:1,d:3)NODE_5:1,(e:1,f:2)x:1)y:1)NODE_9;")
add("multifurcation_rooted", "((a:1,b:1,c:1):1,(d:1,e:1,f:1,g:2):2);")
add("root_edge_trifurcation", "(a:1,b:1,(c:1,d:3):1):0.5;")
add("midpoint_in_tip_edge", "(a:10,b:1,(c:1,d:1):1);")
add("midpoint_ties", "(a:1,b:1,(c:1,d:1):1);")
add("zero_lengths", "(a:0,b:0,(c:0,d:1):0,e:1);")
add("negative_length", "((a:-1,b:2):3,(c:4,d:5):6);")
add("caterpillar_unrooted", "(a:1,b:2,(c:1,(d:2,(e:1,(f:3,g:1):1):1):1):1);")
add("quoted_label_free", "((t1:1,t2:2)n1:3,(t3:4,t4:5)n2:6,t5:2)root;")

# --- bundled treeWAS tree (numbering differs from read.tree; use the string) -
data(tree, package = "treeWAS")
add("treeWAS_data_tree", nw(tree), ndrops = 6)
# an unrooted variant of the same tree (collapse the root bifurcation)
add("treeWAS_data_tree_unrooted", nw(unroot(tree)), ndrops = 6)

# --- random trees ----------------------------------------------------------
for (i in 1:40) {
  n <- sample(c(4:12, 20, 35, 60), 1)
  t <- rtree(n, rooted = TRUE)
  # varied branch lengths, some very long tip edges
  t$edge.length <- rexp(length(t$edge.length), rate = sample(c(1, 5, 50), 1))
  if (runif(1) < 0.3) {
    k <- sample(seq_len(n), 1)
    t$edge.length[t$edge[, 2] == k] <- 100
  }
  kind <- sample(c("rooted", "unrooted", "multi", "multi_unrooted", "labels", "labels_unrooted"), 1)
  if (grepl("unrooted", kind)) t <- unroot(t)
  if (grepl("multi", kind)) {
    internal <- which(t$edge[, 2] > n)
    pick <- internal[runif(length(internal)) < 0.3]
    if (length(pick) > 0) t$edge.length[pick] <- 0
    t <- di2multi(t, tol = 0)
  }
  if (grepl("labels", kind)) {
    t$node.label <- paste0("n", seq_len(t$Nnode))
    if (runif(1) < 0.5) t$node.label <- as.character(round(runif(t$Nnode) * 100))
  }
  # shuffle tip order in the string so numbering != tip.label order
  add(sprintf("random_%02d_%s_n%d", i, kind, n), nw(t))
}

dir.create("crates/treewas/tests/fixtures/tree", showWarnings = FALSE, recursive = TRUE)
writeLines(
  toJSON(cases, digits = NA, auto_unbox = TRUE, null = "null", na = "string", pretty = FALSE),
  "crates/treewas/tests/fixtures/tree/cases.json"
)
cat("wrote", length(cases), "cases\n")
cat("ape", as.character(packageVersion("ape")),
    "phangorn", as.character(packageVersion("phangorn")), "\n")
