# From research/R in diffbind   Rscript verification/rna/probe_65g_shrinkage.R
suppressPackageStartupMessages(library(DESeq2))
d <- deparse(DESeq2::lfcShrink)
k <- grep("fit <- ashr::ash",d,fixed=TRUE)
cat(d[(k-2L):(k+8L)],sep="\n")
print(packageVersion("ashr"))
print(args(ashr::ash))
print(grep("^ash",getNamespaceExports("ashr"),value=TRUE))
