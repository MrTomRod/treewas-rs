suppressMessages({library(ape); library(phangorn)})
mk <- function(nwk, pat){ tr <- read.tree(text=nwk); m <- matrix(pat, ncol=1, dimnames=list(tr$tip.label,NULL)); list(tr=tr, d=as.phyDat(m, type="USER", levels=c(0,1))) }
# 1. fitch on star tree with tips 0,0,1,1 : exact = 2 ; random resolution gives 1 or 2
x <- mk("(a:1,b:1,c:1,d:1);", c(0,0,1,1))
set.seed(1); r <- sapply(1:6, function(i) fitch(x$tr, x$d)); cat("fitch star:", r, "\n")
# 2. ACCTRAN on (((a,b,c),d),e): tips 0,0,1,1,0
y <- mk("(((a:1,b:1,c:1):1,d:1):1,e:1);", c(0,0,1,1,0))
dm <- y$d
print(try(round(sapply(ancestral.pars(y$tr, dm, "ACCTRAN"), function(m) m[1,]), 3)))
# 3. degenerate: 3 tips rooted ((a,b),c)
z <- mk("((a:1,b:1):1,c:1);", c(0,1,1))
print(try(sapply(ancestral.pars(z$tr, z$d, "ACCTRAN"), function(m) m[1,])))
# 4. ties: root of ((a,b),(c,d)) with 0,0,1,1 under ML
w <- mk("((a:1,b:1):1,(c:1,d:1):1);", c(0,0,1,1))
fit <- pml(w$tr, w$d)
for(s in 1:4){ set.seed(s); a <- ancestral.pml(fit, type="ml", return="phyDat"); cat("seed", s, ":", unlist(lapply(a, function(v) v[1])), "\n") }
options(phangorn.ties="first")
for(s in 1:3){ set.seed(s); a <- ancestral.pml(fit, type="ml", return="phyDat"); cat("first seed", s, ":", unlist(lapply(a, function(v) v[1])), "\n") }
