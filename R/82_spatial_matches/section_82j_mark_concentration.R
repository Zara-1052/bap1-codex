# 82_spatial_matches/section_82j_mark_concentration.R
# Is a chromatin mark less concentrated at the center than in nearby DNA after Bap1 loss?
# Unit: a center-to-flank contrast in one adult library across the weighted intervals.
# Inputs: 81e signals, 81d measured widths and 82i weights averaged over assignments.
# Outputs: 82_spatial_matches/tables/{mark_by_library.rds,mark_ratios.tsv.gz,ratio_labels.tsv}
# Working directory: research/R
# Rscript 82_spatial_matches/section_82j_mark_concentration.R

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
})
source("82_spatial_matches/matched_weights.R")
meta <- band_libraries()
averaged <- readRDS(file.path(match_tables,"average_weights.rds"))
labels <- averaged$labels
weights <- averaged$weight
marks <- c("k36me2","k36me3","k4","ub","k27","atac","ring","ac","gst","z")
anchors <- list(c("core","mid"),c("core","outer"),c("center1k","mid"),
                c("center1k","outer"),c("mid","outer"),c("full","outer"))
all_zones <- unique(unlist(anchors))

# 1. For counts, use fragments per kb. The full peak has a different
# width for each anchor. Binned tracks already contain an average
# over bases and retain their original units.
signals <- list()
for (zone in all_zones) {
  d <- panel_marks(zone)
  dna <- panel_dna(zone)
  stopifnot(identical(d$row,averaged$row),identical(dna$row,averaged$row),all(dna$width>0))
  signals[[zone]] <- as.matrix(d[meta$name])
  raw <- which(meta$kind=="count")
  signals[[zone]][,raw] <- signals[[zone]][,raw]/dna$width*1000
}
first <- meta$name[meta$arm=="adult_k36me2"][1]
i <- which(labels$mask=="windows" & labels$spec=="raw_U" & labels$group=="KR")
w <- as.numeric(weights[i, ])
core <- signals$core[,first]
outer <- signals$outer[,first]
print(c(ratio=log2(sum(w*core)/sum(w*outer)),log=sum(w*log2((core+.5)/(outer+.5)))))

# 2. Fit an intercept per collection plus the common genotype term.
# A per-library ratio already removes its common multiplicative scale.
date_adjustment <- function(y,info) {
  # One column per observed date also covers a single-date assay.
  days <- sort(unique(info$collection))
  dates <- outer(info$collection,days,"==")*1
  colnames(dates) <- days
  x <- cbind(dates,mutant=as.numeric(info$gt=="mut"))
  fit <- lm.fit(x,y)
  stopifnot(fit$rank==ncol(x),fit$df.residual>0)
  b <- unname(tail(fit$coefficients,1))
  variance <- sum(fit$residuals^2)/fit$df.residual
  half <- qt(.975,fit$df.residual)*sqrt(solve(crossprod(x))[ncol(x),ncol(x)]*variance)
  data.frame(adjusted=b,adjusted_lo=b-half,adjusted_hi=b+half)
}
# For H3K36me2 also compare the raw sample distributions and enumerate
# all assignments with the same group sizes. The exchange calculation
# describes separation. It does not assume the dates were randomized.
all_labels <- function(y,info) {
  ctrl <- y[info$gt=="ctrl"]
  mut <- y[info$gt=="mut"]
  n <- length(ctrl)
  m <- length(mut)
  v0 <- var(ctrl)/n
  v1 <- var(mut)/m
  df <- (v0+v1)^2/(v0^2/(n-1)+v1^2/(m-1))
  delta <- mean(mut)-mean(ctrl)
  half <- sqrt(v0+v1)*qt(.975,df)
  values <- c(ctrl,mut)
  positions <- combn(seq_along(values),m)
  assigned <- length(values)/n*(colMeans(matrix(values[positions],nrow=m))-mean(values))
  data.frame(ctrl=mean(ctrl),mut=mean(mut),delta,lo=delta-half,hi=delta+half,
          smallest=min(mut)-max(ctrl),largest=max(mut)-min(ctrl),
          total=length(assigned),extreme=sum(abs(assigned)>=abs(delta)-1e-10),n_ctrl=n,n_mut=m)
}

# 3. Ratio compares weighted aggregate signals. Log averages the local
# log ratios after adding 0.5 in the measurement's own units. The
# diluted or secondary libraries enter only the separate all-sample run.
compare_mark <- function(mark,regions) {
  m <- meta[meta$arm==paste0("adult_",mark), ]
  a <- signals[[regions[1]]][,m$name]
  b <- signals[[regions[2]]][,m$name]
  ratio <- log2(as.matrix(weights%*%a)/as.matrix(weights%*%b))
  log <- as.matrix(weights%*%log2((a+.5)/(b+.5)))
  stopifnot(all(is.finite(ratio)),all(is.finite(log)))
  keep <- labels$model %in% c("control","frozen") & labels$spec!="rank" &
            (labels$mask!="distal" | mark=="k36me2")
  observations <- summaries <- list()
  for (scale in c("ratio","log")) {
    z <- if (scale=="ratio") ratio else log
    for (j in which(keep)) {
      id <- data.frame(labels[j, ],anchor=regions[1],reference=regions[2],mark,scale,row.names=NULL)
      observations[[length(observations)+1L]] <- data.frame(id,as.list(z[j, ]),check.names=FALSE)
      for (choice in if (all(m$main)) "primary" else c("primary","all")) {
        selected <- if (choice=="primary") m$main else !is.na(m$main)
        info <- m[selected, ]
        v <- z[j,selected]
        outcome <- date_adjustment(v,info)
        if (mark=="k36me2") {
          extra <- all_labels(v,info)
          stopifnot(abs(extra$delta-outcome$adjusted)<1e-9)
          outcome <- cbind(outcome,extra)
        }
        summaries[[length(summaries)+1L]] <- data.frame(id,selection=choice,outcome)
      }
    }
  }
  list(observed=bind_rows(observations),estimates=bind_rows(summaries))
}
pieces <- list()
for (mark in marks) for (pair in anchors) {
  pieces[[paste(mark,paste(pair,collapse="_"))]] <- compare_mark(mark,pair)
}
observations <- bind_rows(lapply(pieces,"[[","observed"))
estimates <- bind_rows(lapply(pieces,"[[","estimates"))
example <- filter(estimates,mark=="k36me2",anchor=="core",reference=="outer",scale=="ratio")
print(select(example,mask,spec,group,selection,adjusted,adjusted_lo,adjusted_hi,extreme,total))
saveRDS(observations,file.path(match_tables,"mark_by_library.rds"))
write_precise(estimates,file.path(match_tables,"mark_ratios.tsv.gz"))
write_precise(example,file.path(match_tables,"ratio_labels.tsv"))
cat(nrow(estimates),"date-adjusted comparisons saved in",match_tables,"\n")
