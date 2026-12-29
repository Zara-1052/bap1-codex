# 38_gene_contacts/historical/section_38w1b_signal_rounding.R
# Can the display of an unchanged P20 signal differ in its final bit?
# Unit  one 5 kb interval in the browser export, in symbol and start order
# Inputs  38c grid, 38d2 unrounded P20 means, 38w1 viewer positions
# Outputs  historical/viewer_rounding.tsv, viewer_rounding_effects.tsv and
#          viewer_P20.rds. The optional numerical replay uses NumPy via reticulate.
# Working directory  research/R
# Rscript 38_gene_contacts/historical/section_38w1b_signal_rounding.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/formats.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
out <- "38_gene_contacts/historical"
viewer <- readRDS(file.path(input,"viewer/positions.rds"))
measured <- readRDS(file.path(input,"zhao_by_day/ac20.rds"))$signal
grid <- readRDS(file.path(input,"grid.rds"))
np <- reticulate::import("numpy",convert=FALSE)
offset <- .05

# 38w1b.1  Use the same unrounded laboratory-independent signal vector -----
# The browser path first computes log2(P20 + 0.05), then shows
# 2^score - 0.05 in single precision. Evaluate the two numerical
# operations independently and together, without changing any rank.
idx <- grid[viewer$rows,on=.(chrom,start,gene),which=TRUE]
stopifnot(length(measured)==nrow(grid),!anyNA(idx),!anyDuplicated(idx))
signal <- measured[idx]
r_log <- log2(signal+offset)
original_log <- array_from_file(np$log2(np$array(signal+offset)))
original_inverse <- function(score) array_from_file(np$exp2(np$array(score))) - offset
single <- function(x) readBin(writeBin(x,raw(),size=4L),"numeric",n=length(x),size=4L)
native <- single(2^r_log-offset)
replayed <- single(original_inverse(original_log))
stopifnot(all(native==single(viewer$values[,"P20"])))
direct <- single(signal)
change_log <- single(2^original_log-offset)
change_inverse <- single(original_inverse(r_log))
methods <- list(unchanged_signal=direct,base_R=native,prior_log_only=change_log,
                prior_inverse_only=change_inverse,prior_both=replayed)
counts <- rbindlist(lapply(names(methods),function(label) {
    y <- methods[[label]]
    data.table(method=label,differing=sum(y!=replayed),max_abs=max(abs(y-replayed)),
        displayed_four_places=sum(sprintf("%.4f",y)!=sprintf("%.4f",replayed)))
}))
print(counts)

# 38w1b.2  Did the display difference change the initially selected bin? --
# Each gene opens at the first bin attaining its maximum. The high and
# low labels come from 38g2 before the single-precision display step.
audit <- cbind(viewer$rows,signal,r_log,original_log,native,replayed,change_log,change_inverse,direct)
audit[, first_native:=seq_len(.N)==which.max(native),by=gene]
audit[, first_replay:=seq_len(.N)==which.max(replayed),by=gene]
audit[, changed_initial:=first_native!=first_replay]
exceptions <- audit[native!=replayed | changed_initial]
print(exceptions[,.(chrom,start,name,native,replayed,changed_initial)])
write_precise(exceptions,file.path(out,"viewer_rounding.tsv"))
write_precise(counts,file.path(out,"viewer_rounding_effects.tsv"))
saveRDS(list(rows=viewer$rows,values=replayed),file.path(out,"viewer_P20.rds"))
cat("Saved the alternate signal order, retaining all",nrow(viewer$rows),"position labels\n")
