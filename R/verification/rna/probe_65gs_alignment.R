# From research/R   Rscript verification/rna/probe_65gs_alignment.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
root <- file.path(gst_replay,"windows")
dir.create(root,showWarnings=FALSE,recursive=TRUE)
ids <- read.delim(file.path(scale_tables,"bed/win_all_id.sorted.bed"),header=FALSE)$V4
counts <- read_scale("read_windows.rds")
x <- counts[as.character(ids),,drop=FALSE]
stopifnot(all(x>=0),nrow(x)==199515L)
data.table::fwrite(data.frame(row=ids,x),file.path(root,"counts.tsv.gz"),sep="\t")
cat(nrow(x),ncol(x),"independently counted windows\n")
