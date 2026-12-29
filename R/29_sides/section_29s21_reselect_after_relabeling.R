# 29_sides/section_29s21_reselect_after_relabeling.R
# Under each possible H3K36me2 labeling, which summits and flanks enter the comparison?
# Unit    one genotype vector applied to all H3K36me2 measurements in one genomic population
# Inputs  29s20 allowed labels, 29h01 center and 29s01 side K36 panels, 29s02 orientation function
# Outputs 29_sides/tables/ relabeled selections including exact eligibility, weights and balance diagnostics
# From research/R in mariner_env run
# Rscript 29_sides/section_29s21_reselect_after_relabeling.R

library(data.table)
setDTthreads(1L)
source("29_sides/side_selection.R")
out <- side_root
alternatives <- readRDS(file.path(out,"allowed_labels.rds"))$K36
centers <- timing_cohort()
flanks <- side_sites()
center_signal <- readRDS("29_timing/tables/timing_k36.rds")$k36me2
side_signal <- side_k36()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s21.1  Balance pooled intensity at the 5,037 active gains ----
# This check uses all twelve K36 libraries together. The pooled
# mean is invariant to genotype labels. The quartile boundaries
# and balance model must still be recalculated for each assignment.
m <- cbind(center_signal[,1L,],center_signal[,2L,])
design <- candidate_covariates(centers,"loc","k36me2_d")
design <- design[,!grepl("e_me3",colnames(design)),drop=FALSE]
pooled <- rowMeans(m)
design <- cbind(design,pooled=pooled,pooled_sq=pooled^2)
stopifnot(!any(grepl("me3",colnames(design))),nrow(m)==nrow(centers),ncol(m)==12L)
center_match <- function(i) {
  score <- as.vector(m%*%alternatives$coefficients[i,])
  cuts <- as.numeric(quantile(score,c(.25,.75),type=7))
  stopifnot(cuts[2L]>cuts[1L])
  use <- which(score<=cuts[1L] | score>=cuts[2L])
  high <- score[use]>=cuts[2L]
  fit <- overlap_weights(high,design[use,])
  first <- fit$high
  second <- fit$low
  check <- data.table(selected=length(use),side1=sum(high),side2=sum(!high),
       ess_upper=1/sum(first^2),ess_lower=1/sum(second^2),max_smd=max(abs(fit$balance$weighted_smd)),
       separation=sum((first-second)*score[use]))
  list(selected=use,first=first,second=second,check=check,cut=cuts)
}
original <- which(alternatives$labels$original)
example <- center_match(original)
print(example$check)
print(centers[head(example$selected),.(landmark,chrom,center)])
fits <- list(center=parallel::mclapply(seq_len(nrow(alternatives$labels)),center_match,mc.cores=workers))

# 29s21.2  Reorient the two flanks at the 4,437 complete sites ----
# Positive response asymmetry nominates the right. The control
# covariate uses the pooled side difference across all libraries.
# No independent K36 validation pairs remain in this check.
side_match <- function(i,band,matrix,baseline) {
  score <- as.vector(matrix%*%alternatives$coefficients[i,])
  assignment <- list(split=i-1L,score=score,control=baseline,verify=score)
  result <- nominate_flanks(flanks,"pooled",band,"local",.25,assignment)
  a <- result$audit
  if (!a$supported) stop("Unsupported ",band," label ",i)
  use <- result$pick$index
  check <- a[,.(selected=used,side1=right,side2=used-right,ess_upper=ess_right,
              ess_lower=ess_left,max_smd=max_abs_smd,separation=score)]
  list(selected=use,first=result$weight[use,1L],second=result$weight[use,2L],
       check=check,cut=a$cut)
}
for (band in bands) {
  y <- side_signal[[band]]
  delta <- signal_log(y[,"right",])-signal_log(y[,"left",])
  mean_delta <- rowMeans(delta)
  fits[[band]] <- parallel::mclapply(seq_len(nrow(alternatives$labels)),side_match,band=band,
                                     matrix=delta,baseline=mean_delta,mc.cores=workers)
}
diagnostics <- list()
for (band in names(fits)) {
  bad <- which(!vapply(fits[[band]],is.list,TRUE))
  if (length(bad)) stop(band," comparison ",bad[1L]," ",fits[[band]][[bad[1L]]])
  diagnostics[[band]] <- cbind(alternatives$labels,rbindlist(lapply(fits[[band]],"[[","check")))
}
support <- rbindlist(diagnostics,idcol="region")
print(support[original==TRUE])
write_precise(support,file.path(out,"label_support.tsv"))
saveRDS(list(center=centers$landmark,paired=flanks$landmark,fits=fits,columns=colnames(design)),
        file.path(out,"label_assignments.rds"))
cat("Saved",nrow(support),"reselection models in",out,"\n")
