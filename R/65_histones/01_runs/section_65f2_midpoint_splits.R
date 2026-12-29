# 65_histones/01_runs/section_65f2_midpoint_splits.R
# Did the May 2025 window analyses group the same P12 libraries as the later reports?
# Unit    A summit window assigned to a full peak with a measured normalized-count vector.
# Inputs  65c archived runs, three per-library P12 matrices and 63 Bap1 retention.
# Outputs 65_histones/01_runs/partitions/{normalized.rds,orientation.tsv,midpoints.tsv.gz,
#         midpoint_splits.tsv,label_partition_h2aub.tsv,label_partition_h3k27me3.tsv}.
# From research/R run   Rscript 65_histones/01_runs/section_65f2_midpoint_splits.R

source("shared/precision.R")
source("65_histones/01_runs/library_splits.R")
root <- "65_histones/01_runs"
out <- file.path(root,"partitions")
dir.create(out,showWarnings=FALSE)
reports <- readRDS(file.path(root,"tables/reports.rds"))
paths <- read.delim(file.path(root,"tables/run_paths.tsv"))
retention <- read.delim("63_chromatin_identity/corrected/genotype_chromatin.tsv")
data.table::setDTthreads(1L)
cases <- c(H2AK119ub="p12_ub_250823",H3K27ac="p12_ac_261031_fullpeak",H3K27me3="p12_me3_261031_fullpeak")
labels <- list(H2AK119ub=c(may2025="p12_ub_early_2025-05",aug2025="p12_ub_08052025",
                         oct2026="p12_ub_261008_originaldb"),
               H3K27me3=c(may2025="p12_me3_early_2025-05",aug2025_CT="p12_me3_08052025_CT"))

# 1. Preserve the laboratory column order. The shared files span
# two collection years. Check each column against the independent
# deletion screen rather than reassigning samples from correlations.
matrices <- links <- list()
for (mark in names(cases)) {
  source <- paths$path[match(cases[[mark]],paths$label)]
  file <- sub("_diffbind_results[.]txt$","_normalized_counts.csv",source)
  d <- read.csv(file,row.names=1L,check.names=FALSE)
  ids <- grep("^(ctrl|mut)",names(d),value=TRUE)
  stopifnot(identical(ids,paste0(rep(c("ctrl","mut"),4),rep(1:4,each=2))))
  names(d)[1] <- "chr"
  d$coordinate <- paste0(d$chr,":",d$start,"-",d$end)
  stopifnot(!anyDuplicated(d$coordinate))
  matrices[[mark]] <- d
  library <- paste0(mark,"Early",ifelse(startsWith(ids,"ctrl"),"Ctrl","Mut"),sub("^[a-z]+","",ids))
  j <- match(library,retention$library)
  links[[mark]] <- data.frame(mark,file,column=ids,library,proposed=sub("[0-9]+$","",ids),
       mapped=!is.na(j),retention[j,c("label","date","core","flank_A","retA","retA_lo","retA_hi","stateA","verdict")],
       row.names=NULL)
}
saveRDS(matrices,file.path(out,"normalized.rds"))
identity <- do.call(rbind,links)
print(identity[identity$column %in% c("ctrl3","mut2"),c("library","proposed","date","retA","stateA")])
write_precise(identity,file.path(out,"orientation.tsv"))

# 2. Select the last full start at or before the window midpoint.
# Its end is inclusive in this historical check. Preserve unmatched
# positions and those failing the threshold of ten normalized counts.
assign_center <- function(windows,d) {
  mid <- floor((windows$start+windows$end)/2)
  j <- rep(NA_integer_,nrow(windows))
  for (chrom in unique(windows$chr)) {
    i <- which(windows$chr==chrom)
    full <- which(d$chr==chrom)
    full <- full[order(d$start[full])]
    if (!length(full)) next
    rank <- findInterval(mid[i],d$start[full])
    ok <- which(rank>0)
    hit <- ok[mid[i][ok]<=d$end[full[rank[ok]]]]
    j[i[hit]] <- full[rank[hit]]
  }
  columns <- grep("^(ctrl|mut)",names(d))
  average <- rowMeans(d[j,columns])
  data.frame(row=windows$row,center=mid,window=windows$coordinate,full_row=j,
      parent=d$coordinate[j],mean_count=average,eligible=!is.na(j) & average>=10)
}
example <- assign_center(reports[["p12_ub_early_2025-05"]]$data,matrices$H2AK119ub)
print(head(example,3))

# 3. Compare all 35 splits. Averaging counts before taking logs
# matches the first audit. The next test uses maximum overlap
# and the mean of logs, retaining the unshrunk reference target.
assignments <- tests <- list()
for (mark in names(labels)) {
  d <- matrices[[mark]]
  score <- list()
  for (run in names(labels[[mark]])) {
    windows <- reports[[labels[[mark]][[run]]]]$data
    mapping <- assign_center(windows,d)
    use <- mapping$eligible
    X <- as.matrix(d[mapping$full_row[use],grep("^(ctrl|mut)",names(d))])
    result <- split_four(X,data.frame(r=windows$Fold[use]))
    score[[run]] <- rank_splits(result,run,sum(use))
    assignments[[paste(mark,run)]] <- data.frame(mark,run,mapping)
    print(head(score[[run]],2),row.names=FALSE)
  }
  ranked <- do.call(rbind,score)
  tests[[mark]] <- data.frame(mark,ranked)
  suffix <- if (mark=="H2AK119ub") "h2aub" else "h3k27me3"
  write_precise(subset(ranked,rank<=3L),file.path(out,paste0("label_partition_",suffix,".tsv")))
}
write_precise(do.call(rbind,assignments),file.path(out,"midpoints.tsv.gz"))
write_precise(do.call(rbind,tests),file.path(out,"midpoint_splits.tsv"))
cat("Saved all candidate 4 + 4 groupings in",out,"\n")
