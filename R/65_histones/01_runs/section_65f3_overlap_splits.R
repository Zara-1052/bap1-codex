# 65_histones/01_runs/section_65f3_overlap_splits.R
# Is the inferred May grouping robust to the overlap rule and shrinkage?
# Unit    A May summit matched to the full peak with the largest shared span.
# Inputs  65c reports and 65f2 normalized P12 count matrices.
# Outputs 65_histones/01_runs/partitions/{v_may_partition,ranked_groups,
#         matched_windows}.tsv and largest_overlap.tsv.gz with alternative assignments.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65f3_overlap_splits.R

suppressPackageStartupMessages(library(GenomicRanges))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
source("65_histones/01_runs/library_splits.R")
folder <- "65_histones/01_runs/partitions"
reports <- readRDS("65_histones/01_runs/tables/reports.rds")
matrices <- readRDS(file.path(folder,"normalized.rds"))
ids <- grep("^(ctrl|mut)",names(matrices[[1]]),value=TRUE)
releases <- list(H2AK119ub=c("p12_ub_early_2025-05","p12_ub_08052025"),
                H3K27me3=c("p12_me3_early_2025-05","p12_me3_08052025_CT"))
data.table::setDTthreads(1L)

# 1. The independent review matched May and August on chromosome
# and start. Verify that including both endpoints gives the same
# one-to-one match. Preserve the difference of group means as an
# unshrunk alternative to the reported Fold.
identity <- assignments <- estimates <- ranked <- list()
for (mark in names(releases)) {
  may <- reports[[releases[[mark]][1]]]$data
  august <- reports[[releases[[mark]][2]]]$data
  d <- matrices[[mark]]
  j <- match(paste(may$chr,may$start),paste(august$chr,august$start))
  stopifnot(!anyNA(j),!anyDuplicated(j),identical(may$coordinate,august$coordinate[j]))
  identity[[mark]] <- data.frame(mark,may=nrow(may),august=nrow(august),shared=length(j),
      max_abs=max(abs(may$Conc-august$Conc[j])),r=cor(may$Fold,august$Fold[j]))
  print(identity[[mark]])

  # 2. The comparison used the numerical starts as BED in both
  # matrices. Repeat after restoring the summit's inclusive start.
  # For this check only, count every mapped window with no CPM filter.
  for (shift in 0:1) {
    w <- transform(may,start=start-shift)
    a <- bed_ranges(w)
    b <- bed_ranges(d)
    chrom <- union(seqlevels(a),seqlevels(b))
    seqlevels(a) <- chrom
    seqlevels(b) <- chrom
    overlap <- findOverlaps(a,b,ignore.strand=TRUE)
    i <- queryHits(overlap)
    p <- subjectHits(overlap)
    span <- pmin(w$end[i],d$end[p])-pmax(w$start[i],d$start[p])
    order <- order(i,-span,d$start[p],d$end[p])
    k <- i[order]
    candidate <- data.frame(mark,shift,wid=w$row[k],parent=p[order]-1L,overlap=span[order],
       selected=!duplicated(k),ties=duplicated(paste(k,span[order])))
    assignments[[paste(mark,shift)]] <- candidate
    best <- subset(candidate,selected)
    window <- best$wid+1L
    X <- as.matrix(d[best$parent+1L,ids])
    print(table(candidate$ties))

    # 3. This time average the log2(count+1) values in each arm.
    # Compare all 35 splits to the May Fold, the unshrunk May group
    # difference, and the August Fold at the same genomic position.
    targets <- data.frame(r_may=may$Fold[window],r_aug=august$Fold[j[window]],
                          r_may_concdiff=may$A[window]-may$B[window])
    splits <- split_four(X,targets,log_first=TRUE)
    estimates_here <- data.frame(mark,shift,splits,abs_may=abs(splits$r_may),
                       abs_cd=abs(splits$r_may_concdiff),abs_aug=abs(splits$r_aug))
    estimates[[paste(mark,shift)]] <- estimates_here
    for (name in names(targets)) {
      groups <- splits
      groups$r <- groups[[name]]
      ranked[[paste(mark,shift,name)]] <- data.frame(mark,shift,rank_splits(groups,name,nrow(X)))
    }
  }
}
write_precise(do.call(rbind,identity),file.path(folder,"matched_windows.tsv"))
write_precise(do.call(rbind,assignments),file.path(folder,"largest_overlap.tsv.gz"))
write_precise(do.call(rbind,estimates),file.path(folder,"v_may_partition.tsv"))
ranked <- do.call(rbind,ranked)
print(subset(ranked,rank==1L))
write_precise(ranked,file.path(folder,"ranked_groups.tsv"))
cat("Saved independent choices of grouping, support and contrast in",folder,"\n")
