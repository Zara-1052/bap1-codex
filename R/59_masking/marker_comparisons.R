# 59_masking/marker_comparisons.R
# One center and two flanking arms in base coordinates. These are
# independent of the 250 bp grid used for the DNA windows.
source("59_masking/fragment_positions.R")

# Report log2 central CPM per landmark and log2 central density
# relative to the flanks. Pool counts across landmarks within a
# library before either ratio. No offset is used here.
landmark_counts <- function(sample,sets) {
  data <- fragment_counts(sample)
  counts <- data$landmarks
  day <- if (sample$assay=="H3K4me3_normal") sample$condition else as.character(sample$day)
  selected <- list()
  for (split in names(sets)) for (name in names(sets[[split]])) {
    i <- sets[[split]][[name]]
    total <- colSums(counts[i, , ,drop=FALSE])
    denominator <- data$totals
    stopifnot(identical(rownames(total),names(denominator)),all(total>0))
    center <- total[,"center"]
    flank <- total[,"flank"]
    selected[[paste(split,name)]] <- data.frame(run=sample$run,label=sample$label,collection=day,
        reference=sample$index,condition=sample$condition,screen=as.integer(split),group=name,
        n=length(i),method=names(denominator),library=denominator,center,flank,
        signal=log2((center/length(i))*1e6/denominator),local=log2((center/1001)/(flank/3000)),
        row.names=NULL)
  }
  dplyr::bind_rows(selected)
}

# At each library, contrast two external definitions using the
# same filter. A difference of log signals removes library scaling.
paired_landmarks <- function(summaries,left,right) {
  keys <- c("run","label","collection","reference","condition","method","n")
  a <- summaries[summaries$group==left, ]
  b <- summaries[summaries$group==right, ]
  d <- dplyr::inner_join(a,b,by=keys,relationship="one-to-one",suffix=c("_left","_right"))
  stopifnot(nrow(d)==nrow(a),nrow(d)==nrow(b))
  data.frame(d[keys],group=paste(left,right,sep="_vs_"),signal=d$signal_left-d$signal_right,
             local=d$local_left-d$local_right)
}
