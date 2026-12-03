suppressMessages(library(treeWAS))
tr <- ape::read.tree(text="((a:1,b:1):1,(c:1,d:1):1);")
num <- cbind(bal=c(0,0,1,1), oneNA=c(1,1,NA,NA), zeroNA=c(0,0,NA,NA), mix=c(0,1,NA,NA), plain=c(0,1,1,1))
rownames(num) <- tr$tip.label
lg <- num == 1
cat("NUMERIC\n"); print(suppressWarnings(get.ancestral.pars(num, tr))[5,])
cat("LOGICAL\n"); print(suppressWarnings(get.ancestral.pars(lg, tr))[5,])
