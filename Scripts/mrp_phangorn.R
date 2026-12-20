
# MRP por parsimonia (phangorn). Argumentos: matriz.tsv prefijo n_bootstrap semilla
suppressPackageStartupMessages(library(phangorn))
a <- commandArgs(TRUE); set.seed(as.integer(a[4])); nb <- as.integer(a[3])
d <- as.matrix(read.table(a[1], header=TRUE, sep="\t", row.names=1, colClasses="character",
                          check.names=FALSE, comment.char="", quote=""))
dat <- phyDat(d, type="USER", levels=c("0","1"), ambiguity="?")
st <- pratchet(dat, maxit=1000, minit=50, k=15, all=TRUE, trace=0)
if (inherits(st, "phylo")) st <- c(st)
ps <- sapply(st, function(t) parsimony(t, dat))
best <- st[ps == min(ps)]
best <- lapply(best, function(t){ t <- unroot(t); t$edge.length <- NULL; t$node.label <- NULL; t })
class(best) <- "multiPhylo"
best <- unique(best)
estr <- consensus(best, p=1)
mayo <- consensus(best, p=0.5)
write.tree(best, file=paste0(a[2], "_MPTs.nwk"))
write.tree(estr, file=paste0(a[2], "_estricto_MPTs.nwk"))
write.tree(mayo, file=paste0(a[2], "_mayoria_MPTs.nwk"))
cat("PARSIMONIA", min(ps), length(best), "\n")
if (nb > 0) {
  f <- function(x) { t <- pratchet(x, maxit=200, minit=10, k=5, trace=0, all=FALSE); t$edge.length <- NULL; t }
  bs <- bootstrap.phyDat(dat, f, bs=nb)
  write.tree(bs, file=paste0(a[2], "_bootstrap_reps.nwk"))
}
