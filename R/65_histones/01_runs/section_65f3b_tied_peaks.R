# 65_histones/01_runs/section_65f3b_tied_peaks.R
# Can equal-length overlaps change the inferred May grouping?
# Unit    One tied parent choice, and each of 35 groupings after assigning that window.
# Inputs  65f3 overlap candidates and scores, 65c reports and 65f2 normalized matrices.
# Outputs 65_histones/01_runs/partitions/{equal_overlap,tied_splits,tie_effects}.tsv.
# From research/R run   Rscript 65_histones/01_runs/section_65f3b_tied_peaks.R

source("shared/precision.R")
source("65_histones/01_runs/library_splits.R")
folder <- "65_histones/01_runs/partitions"
overlap <- read.delim(file.path(folder,"largest_overlap.tsv.gz"))
prior <- read.delim(file.path(folder,"v_may_partition.tsv"))
reports <- readRDS("65_histones/01_runs/tables/reports.rds")
matrices <- readRDS(file.path(folder,"normalized.rds"))
data.table::setDTthreads(1L)

# 1. The historical algorithm sorted solely by the amount of
# overlap. The first row after that sort is not stable when
# amounts tie. Inspect the only ambiguous top assignment.
d <- subset(overlap,mark=="H3K27me3" & shift==0L)
best <- d[d$selected,]
maximum <- best$overlap[match(d$wid,best$wid)]
leading <- d[d$overlap==maximum,]
tie <- leading[duplicated(leading$wid) | duplicated(leading$wid,fromLast=TRUE),]
stopifnot(nrow(tie)==2L,length(unique(tie$wid))==1L)
may <- reports[["p12_me3_early_2025-05"]]$data
august <- reports$p12_me3_08052025_CT$data
counts <- matrices$H3K27me3
evidence <- data.frame(tie,window=may$coordinate[tie$wid+1L],full=counts$coordinate[tie$parent+1L])
print(evidence)
write_precise(evidence,file.path(folder,"equal_overlap.tsv"))

# 2. Reverse the tie. This changes the counts assigned to a single
# May window. Hold all other overlaps and every group assignment
# fixed. The converted BED alternative in 65f3 is untied.
best$parent[match(tie$wid[1L],best$wid)] <- tie$parent[which.max(counts$start[tie$parent+1L])]
w <- best$wid+1L
j <- match(may$coordinate[w],august$coordinate)
X <- as.matrix(counts[best$parent+1L,grep("^(ctrl|mut)",names(counts))])
target <- data.frame(r_may=may$Fold[w],r_aug=august$Fold[j],r_may_concdiff=may$A[w]-may$B[w])
late <- split_four(X,target,log_first=TRUE)
late <- data.frame(mark="H3K27me3",shift=0L,late,abs_may=abs(late$r_may),
                   abs_cd=abs(late$r_may_concdiff),abs_aug=abs(late$r_aug))
earlier <- subset(prior,mark=="H3K27me3" & shift==0L)
stopifnot(identical(late$groupA,earlier$groupA),identical(late$groupB,earlier$groupB))
sensitivity <- lapply(names(target),function(name) {
  x <- earlier[[name]]
  y <- late[[name]]
  data.frame(field=name,maximum=max(abs(x-y)),published_changes=sum(round(x,4)!=round(y,4)),
      different_rank=sum(rank(abs(x))!=rank(abs(y))),winner_changed=which.max(abs(x))!=which.max(abs(y)))
})
summary <- do.call(rbind,sensitivity)
print(summary)
write_precise(late,file.path(folder,"tied_splits.tsv"))
write_precise(summary,file.path(folder,"tie_effects.tsv"))
cat("Saved both historical tie assignments in",folder,"\n")
