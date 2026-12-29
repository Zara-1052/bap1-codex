# 29_k36/section_29k19_six_pair_outcomes.R
# Do the six-pair groups show concordant me3, RNA and DNA changes?
# Unit    a library-level weighted difference, a paired contrast or a chromosome-level resample
# Inputs  29k18 pooled weights, 29l0 paired arrays, 03b summit signals and 01 sample identities
# Outputs 29_k36/tables/six/ library contrasts, DNA readouts, batch differences and resampling intervals
# From research/R in mariner_env run
# Rscript 29_k36/section_29k19_six_pair_outcomes.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("29_k36/replicate_panels.R")
out <- "29_k36/tables/six"
weights <- readRDS(file.path(out,"six_weights.rds"))
metadata <- fread("01_measurements/tables/evoc_samples.tsv")
d <- joint_sites()
me3 <- me3_library_signals(d)
local <- as.data.table(read_panel("ub","local"))
local <- local[match(d$row,row)]
stopifnot(identical(local$center,d$center),identical(metadata$sample_id,dna_key$sample_id))
measure <- as.matrix(local[,..dna_fields])
rownames(measure) <- d$landmark
stopifnot(all(is.finite(measure)))
calibration <- alternate_controls()
versions <- c("exchange_rescaled","exclude_rescaled")
chromosome_tests <- c("joint_all6_reestimated","k36me2_balanced","k36me3_balanced")

# 29k19.1  Measure the two arms in every library ----
# For H3K27me3 use a ratio on the original signal scale, followed
# by paired contrasts of log2 ratios. For nuclear RNA subtract the
# weighted group means of log2 CPM in the four held-out pairs.
library_results <- function(w,rna) {
  ratios <- me3_readouts(me3,w$landmark,w$high,w$low)$ratios
  histone <- ratios[,.(outcome=paste0("me3_",window),estimate=ratioD,lower=ratio_low,
                         upper=ratio_high,pairs=4L,minimum,maximum)]
  paired <- rna[,rna_held+7L]-rna[,rna_held]
  rna_change <- as.vector(crossprod(w$high-w$low,paired))
  rbind(histone,cbind(data.table(outcome="rna_held"),paired_interval(rna_change)))
}

# 29k19.2  Keep DNA sample identity through both averages ----
# Within each summit these are mean fractions over CpGs measured
# in all sixteen libraries. A summit receives its site weight once,
# even if it contains many more CpGs than another summit.
dna_results <- function(w) {
  x <- measure[w$landmark,,drop=FALSE]
  y <- matrix(crossprod(w$high,x),ncol=2L,byrow=TRUE)
  z <- matrix(crossprod(w$low,x),ncol=2L,byrow=TRUE)
  key <- metadata[,.(stage,library=sample_id,batch=ifelse(stage=="adult",as.integer(batch),0L),sex,condition)]
  arms <- list(mc=1L,hmc=2L,sum=1:2)
  rbindlist(lapply(names(arms),function(k) {
    hi <- rowSums(y[,arms[[k]],drop=FALSE])
    lo <- rowSums(z[,arms[[k]],drop=FALSE])
    cbind(key,data.table(mark_cg=k,h=hi,l=lo,diff=hi-lo))
  }))
}

# 29k19.3  Update the two K36me2 measurements for chromosome tests ----
# Preserve the original site labels. Only the measured me2 level
# and response in this follow-up now use the six complete pairs.
estimates <- dna_rows <- resampled <- list()
for (use in c("all","training","holdout")) {
  x <- joint_sites(use)
  panels <- k36_panels(x,six=TRUE)
  a <- panels$k36me2
  x[,k36me2_c:=ordered_mean(a[,1,])]
  x[,k36me2_d:=ordered_mean(a[,2,])-k36me2_c]
  x <- with_alternative_controls(x,calibration)
  draws <- location_draws(x$chrom)
  for (w in split(weights[scope==use],by="contrast",sorted=FALSE)) {
    stopifnot(identical(x$landmark,w$landmark))
    id <- data.table(scope=use,contrast=w$contrast[1L],upper_ess=1/sum(w$high^2),lower_ess=1/sum(w$low^2))
    estimates[[length(estimates)+1L]] <- cbind(id,library_results(w,panels$rna))
    dna_rows[[length(dna_rows)+1L]] <- cbind(id,dna_results(w))
    if (id$contrast %in% chromosome_tests) {
      effects <- weighted_site_effects(x,w$high,w$low,fields=c(outcome_fields,versions),draws=draws,pooled=TRUE)
      resampled[[length(resampled)+1L]] <- cbind(id,effects)
    }
  }
}
tests <- rbindlist(estimates)
dna <- rbindlist(dna_rows)
intervals <- rbindlist(resampled)
print(tests[scope=="all" & outcome %in% c("me3_local","rna_held"),.(contrast,outcome,estimate,lower,upper)])
write_precise(tests,file.path(out,"six_outcomes.tsv.gz"))
write_precise(dna,file.path(out,"six_cg_libraries.tsv.gz"))
write_precise(intervals[feature %in% outcome_fields],file.path(out,"six_chromosome.tsv.gz"))
write_precise(intervals[feature %in% versions],file.path(out,"six_recalibrated.tsv"))

# 29k19.4  Compare batch-specific estimates after the sex split ----
# Subtract the control arm difference within each sex and batch.
# Average sexes equally within a batch. P12 is excluded here.
changes <- dcast(dna[stage=="adult"],scope+contrast+mark_cg+batch+sex~condition,value.var="diff",fun.aggregate=mean)
changes[,change:=mutant-control]
changes[,group:=paste0("batch",batch,"_",sex)]
batch_table <- dcast(changes,scope+contrast+mark_cg~group,value.var="change")
batch_table[,batch1:=(batch1_male+batch1_female)/2]
batch_table[,batch2:=(batch2_male+batch2_female)/2]
print(batch_table[scope=="all" & contrast %in% chromosome_tests])
write_precise(batch_table,file.path(out,"six_cg_by_batch.tsv"))
cat("Saved paired and genomic estimates under",out,"\n")
