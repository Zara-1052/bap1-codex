# verification/chromatin/check_28panel.R
# The source accumulated the same binary single-precision BigWig
# intervals in order. Require exact area for each indexed segment.
# Allow 1e-13 relative on aggregate totals, 1e-12 absolute on ratios,
# and exact PASS decisions and Spearman order.
# Working directory: research/R
# Rscript verification/chromatin/check_28panel.R

source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
raw <- file.path(work,"retained/opus/prc2_panel/signal")
table <- "28_prc2/tables"
archive <- "../investigations/prc2_panel/results"
records <- fread(file.path(table,"summary.tsv"))
# The pooled summary preceded the three positive controls. Their
# additional per-library receipts are retained in the same directory.
first <- fread(file.path(raw,"summary.tsv"))
added <- rbindlist(lapply(list.files(raw,"^POS.*[.]summary[.]tsv$",full.names=TRUE),fread))
stopifnot(nrow(first)==16L,nrow(added)==3L)
compare_tables("28_panel_totals",records,rbind(first,added),"library",
                "readable_total",0,1e-13)
labels <- readRDS("22_ubiquitin/tables/segments.rds")
stopifnot(all(labels$seg==seq_len(nrow(labels))-1L))
checks <- list()
for (lib in records$library) {
  before <- read_npy(file.path(raw,paste0(lib,".npy")))
  now <- readRDS(file.path(table,"area",paste0(lib,".rds")))
  stopifnot(length(before)==nrow(labels),length(now)==nrow(labels))
  diff <- abs(before-now)
  j <- which.max(diff)
  checks[[lib]] <- data.table(library=lib,n=length(now),different=sum(before!=now),
       max_delta=diff[j],segment=if(diff[j]>0)j-1L else NA_integer_,empty=sum(now==0))
  if(diff[j]>0) print(labels[j,])
}
summary <- rbindlist(checks)
print(summary)
write_precise(summary,"verification/chromatin/28_prc2_areas.tsv")
stopifnot(all(summary$different==0L))
for (name in c("enrichment","gate","prep_check")) {
  file <- paste0(name,".tsv")
  x <- fread(file.path(table,file))
  y <- fread(file.path(archive,file))
  key <- if (name=="gate") "antibody" else "library"
  numeric <- names(x)[vapply(x,is.numeric,logical(1L))]
  threshold <- list(me3_only=2,bivalent=c(2,5),min_ctrl_me3_only=2,min_ctrl_bivalent=2,spearman_vs_260810=.8)
  compare_tables(paste0("28_panel_",name),x,y,key,numeric,1e-12,thresholds=threshold)
}
z <- fread(file.path(table,"profile_precision.tsv"))
stopifnot(all(z$historical==z$full))
cat(sum(summary$n),"per-segment measurements, 19 enrichment rows and all decisions verified.\n")
