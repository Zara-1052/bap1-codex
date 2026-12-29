# Rscript verification/rna/inspect_65_diffbind.R from research/R, environment diffbind
# Expose the installed calculation steps used by the historical audit.
suppressPackageStartupMessages(library(DiffBind))
ns <- asNamespace("DiffBind")
for (name in c("dba.count","pv.counts","pv.countOverlaps","pv.getPlotData","dba.plotPCA","pv.plotPCA",
              "pv.activefun","pv.getCountsLowMem","pv.BAMstats","cpp_count_reads","pv.bamReads","pv.getCounts","pv.Recenter","pv.pcmask","pv.setScore","pv.DBAreport","pv.do_getCounts","pv.DESeq2","pv.DESeq2ContrastResults","pv.normalize","pv.normfacsLIB")) {
 if (!exists(name,envir=ns,inherits=FALSE)) next
 cat("\n##",name,"\n")
 cat(deparse(get(name,envir=ns)),sep="\n")
}
for (name in ls(ns,all.names=TRUE)) {
 fn <- get(name,envir=ns)
 if (!is.function(fn)) next
 lines <- grep("prcomp|princomp|[.]Call[(]|fragmentSize|Reads will be counted|RPKM <-",deparse(fn),value=TRUE)
 if (length(lines)) cat("\n",name,"\n",lines,sep="\n")
}
print(sessionInfo())
