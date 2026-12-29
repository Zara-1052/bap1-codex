# 85_region_review/section_85r12_CAC_curvature.R
# Does allowing the slope to change make protected CAC useful for predicting H share?
# Unit: one 25 kb test bin, with knots determined by the remaining chromosomes.
# Inputs: 85r01 pilot cohort, 80g control variables, 85r07 numerical sensitivity.
# Outputs: 85_region_review/fits/curve_*.rds and tables/{training_knots,
#          shape_chrom,shape_gains,shape_zero_changes}.tsv
# Working directory: research/R
# Rscript 85_region_review/section_85r12_CAC_curvature.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/linear_knots.R")
data.table::setDTthreads(1L)
dir.create(review_fits,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data <- review_design(TRUE)
corrected <- remove_artificial_signs(data)
covariates <- read_design("raw")$models$all
outcomes <- as.matrix(data[curve_outcomes])
additions <- list(linear=c("base_sse","linear_sse"),curvature=c("linear_sse","curve_sse"),
                  combined=c("base_sse","curve_sse"))
stopifnot(!any(c(exposure_fields,curve_outcomes) %in% covariates))

# 1. The score uses prediction on a new chromosome. Each new column
# is zero below its knot and increases linearly above it. This lets
# the local slope change without a discontinuous level shift.
example <- test_chromosome(data,outcomes,"chr1","emseq_CAC",character())
print(example$knots)
print(example$block)
print(head(curve_design(data,"emseq_CAC",character(),example$knots)))

# 2. Aggregate the fixed errors by chromosome. Compare adding the
# straight line, adding curvature and adding both terms together.
gains <- function(chromosomes) {
  rows <- list()
  for (target in curve_outcomes) {
    d <- chromosomes[chromosomes$outcome==target, ]
    stopifnot(nrow(d)==19L,abs(sum(d$sst)-sum((outcomes[,target]-mean(outcomes[,target]))^2))<1e-6)
    for (name in names(additions)) {
      pair <- additions[[name]]
      values <- score_change(d[[pair[1]]],d[[pair[2]]],d$sst)
      rows[[paste(target,name)]] <- data.frame(outcome=target,addition=name,bins=nrow(data),values)
    }
  }
  bind_rows(rows) %>% rename(Q2_before=before,Q2_after=after,wins=better)
}
study <- function(exposure,base,exact=FALSE) {
  d <- if (exact) corrected else data
  control <- if (base=="alone") character() else covariates
  results <- setNames(lapply(autosomes,function(chr)
              test_chromosome(d,outcomes,chr,exposure,control)),autosomes)
  path <- paste0("curve_",if (exact) "ties_" else "",exposure,"_",base,".rds")
  saveRDS(lapply(results,function(a) a[c("models","knots")]),file.path(review_fits,path))
  by_chr <- bind_rows(lapply(results,"[[","block"))
  thresholds <- do.call(rbind,lapply(results,"[[","knots"))
  colnames(thresholds) <- paste0("p",knot_percent)
  cat(exposure,base,"corrected",exact,"knots at",knot_percent,"\n")
  list(scores=data.frame(exposure,base,gains(by_chr)),blocks=data.frame(exposure,base,by_chr),
       knots=data.frame(exposure,test_chrom=autosomes,thresholds,row.names=NULL))
}

# 3. The four male pilot measurements and the deep genotype tracks
# differ in both sample support and coverage. Compare the same bins.
# The exact-zero sensitivity changes only adjusted models.
jobs <- expand.grid(exposure=exposure_fields,base=c("alone","chromatin_RNA_PC"),stringsAsFactors=FALSE)
jobs$exact <- FALSE
jobs <- bind_rows(jobs,transform(filter(jobs,base!="alone"),exact=TRUE))
fit <- parallel::mclapply(seq_len(nrow(jobs)),function(i)
      study(jobs$exposure[i],jobs$base[i],jobs$exact[i]),mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(fit,is.list,TRUE))
if (length(bad)) { print(jobs[bad[1], ]); stop(fit[[bad[1]]]) }
collect <- function(i,tag) bind_rows(lapply(fit[i],"[[",tag))
summary <- collect(!jobs$exact,"scores")
blocks <- collect(!jobs$exact,"blocks")
knots <- collect(jobs$base=="alone","knots")
after <- collect(jobs$exact,"scores")
before <- filter(summary,base!="alone")
id <- c("exposure","base","outcome","addition")
stopifnot(identical(before[id],after[id]))
sensitivity <- data.frame(before[id],original=before$delta,corrected=after$delta,shift=after$delta-before$delta,
              lo=after$genome_lo,hi=after$genome_hi,wins_changed=after$wins!=before$wins,
              sign_changed=sign(after$delta)!=sign(before$delta),
              interval_changed=(after$genome_lo>0)!=(before$genome_lo>0) |
                               (after$genome_hi<0)!=(before$genome_hi<0))
print(filter(summary,outcome %in% c("F_T","F_share"),addition=="combined"))
print(sensitivity[which.max(abs(sensitivity$shift)), ])
write_precise(knots,file.path(region_tables,"training_knots.tsv"))
write_precise(summary,file.path(region_tables,"shape_gains.tsv"))
write_precise(blocks,file.path(region_tables,"shape_chrom.tsv"))
write_precise(sensitivity,file.path(region_tables,"shape_zero_changes.tsv"))
cat(nrow(summary),"model contrasts and",nrow(blocks),"test losses in",region_tables,"\n")
