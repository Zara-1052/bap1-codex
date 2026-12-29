suppressPackageStartupMessages({library(DiffBind);library(DESeq2)})
n <- asNamespace("DiffBind")
for (key in ls(n,all.names=TRUE)) {
  f <- get(key,envir=n)
  if (!is.function(f)) next
  lines <- deparse(f)
  if (any(grepl("nbinomWaldTest|DESeqDataSetFromMatrix|lfcShrink|norm[$]filter.val",lines))) {
    cat("##",key,"\n")
    cat(lines,sep="\n")
  }
}
for (stage in c("full","summit")) {
  f <- readRDS(file.path("65_histones/01_runs/early_ub",stage,"fit.rds"))
  x <- f$object
  dds <- x$DESeq2$DEdata
  print(dds)
  print(design(dds))
  print(head(counts(dds)))
  print(colData(dds))
  print(head(rownames(dds)))
  print(tail(rownames(dds)))
  print(setdiff(seq_len(nrow(x$binding)),as.numeric(rownames(dds))))
  print(head(x$contrasts[[1]]$DESeq2$de))
  print(table(apply(x$binding[,-c(1:3)],1L,max)>=1))
}
