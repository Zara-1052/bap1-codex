# 31_panels/historical/section_31p8_new_draws.R
# What changes when the older null is drawn again or the mask boundary is repaired?
# Unit  a permutation result for one query and target in a dated experiment
# Inputs  31p3 independent draws and 31p4 recounted pair observations
# Outputs  31_panels/historical/crosswise/{new_results.tsv,repeatability.tsv,
#          new_summary.tsv,boundary.tsv}
# Working directory  research/R. Rscript 31_panels/historical/section_31p8_new_draws.R
# These tests do not replace the original historical statistics.

source("31_panels/historical/crosswise_inputs.R")
source("31_panels/historical/crosswise_scores.R")
design <- fread(file.path(out,"new_streams.tsv"))
earlier <- fread(file.path(out,"statistics.tsv"))
keys <- c("archive","source","target")

# 31p8.1  Recompute the one-sided inclusive empirical tail ----------------
# The original alternative is selected by comparing the measured count
# with the permutation mean. That choice is itself data-dependent.
summarize_draws <- function(d,values,policy) {
    stopifnot(nrow(values)==10000L,identical(d$target,colnames(values)))
    mean_random <- colMeans(values)
    sd_random <- apply(values,2L,sd)
    diff <- sweep(values,2L,d$overlaps,"-")
    smaller <- d$overlaps<mean_random
    tail <- ifelse(smaller,colSums(diff<=0),colSums(diff>=0))
    p <- (tail+1)/(nrow(values)+1)
    z <- round((d$overlaps-mean_random)/sd_random,4)
    empty <- d$overlaps==0 & mean_random==0
    p[empty] <- 1
    z[empty] <- NA_real_
    cbind(d[,.(archive,source,target,n_query,n_target,overlaps)],
       data.table(policy,mean_random,sd_random,smaller,p,standardized=z,normalized=z/sqrt(d$n_query),
             log2Ratio=overlap_ratio(d$overlaps,mean_random),within=round(p.adjust(p,"BH"),4)))
}
tables <- list()
for (i in seq_len(nrow(design))) {
    task <- design[i]
    path <- file.path(out,"draws",paste0(task$archive,"_",task$position,".rds"))
    if (!file.exists(path)) stop("First missing 31p3 set ",path)
    saved <- readRDS(path)
    stopifnot(saved$task$seed==task$seed,saved$task$source==task$source)
    observed <- earlier[archive==task$archive & source==task$source]
    tables[[length(tables)+1L]] <- summarize_draws(observed,saved$initial$values,"initial")
    if (!is.null(saved$corrected)) {
        tables[[length(tables)+1L]] <- summarize_draws(observed,saved$corrected$values,"strict")
    }
}
fresh <- rbindlist(tables)
fresh[, `:=`(reported_q=p.adjust(within,"BH"),global_q=p.adjust(p,"BH")),by=.(archive,policy)]
write_precise(fresh,file.path(out,"new_results.tsv"))

# 31p8.2  Compare independent means on their simulation error scale --------
# Both runs had 10,000 draws. Compare the same permuted column in both
# analyses. No agreement about the exact random coordinates is assumed.
comparison <- merge(fresh[policy=="initial"],earlier[,.(archive,source,target,archived_mean=mean,
             archived_sd=sd,archived_q=Padj,aligned=log2_ratio)],by=keys)
comparison[, `:=`(z_gap=(mean_random-archived_mean)/sqrt((sd_random^2+archived_sd^2)/10000),
                changed_sign=sign(log2Ratio)!=sign(aligned),changed_call=(reported_q<.05)!=(archived_q<.05))]
summary <- comparison[,.(n=.N,worst= max(abs(z_gap),na.rm=TRUE),
           signs=sum(changed_sign,na.rm=TRUE),calls=sum(changed_call,na.rm=TRUE)),by=archive]
print(summary)
print(comparison[order(-abs(z_gap))][1:4,.(archive,source,target,archived_mean,mean_random,z_gap)])
write_precise(comparison,file.path(out,"repeatability.tsv"))
write_precise(summary,file.path(out,"new_summary.tsv"))

# 31p8.3  Separate the one-base exclusion from the universe choice --------
# After the first differing rejection the two streams need not stay in
# phase. Their difference includes Monte Carlo noise as well as the
# corrected boundary rule. The measured coordinates remain fixed.
boundary <- merge(fresh[policy=="initial"],fresh[policy=="strict"],by=keys,
                  suffixes=c("_initial","_strict"))
boundary[, `:=`(mean_difference=mean_random_strict-mean_random_initial,
                 changed_sign=sign(log2Ratio_initial)!=sign(log2Ratio_strict),
                 changed_call=(reported_q_initial<.05)!=(reported_q_strict<.05))]
print(boundary[,.(n=.N,signs=sum(changed_sign),calls=sum(changed_call)),by=archive])
write_precise(boundary,file.path(out,"boundary.tsv"))
cat("Saved new randomization summaries and boundary sensitivity in",out,"\n")
