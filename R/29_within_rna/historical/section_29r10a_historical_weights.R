# 29_within_rna/historical/section_29r10a_historical_weights.R
# Historical only. Which last digits of an overlap weight affect a gene sign?
# Unit    One independently refitted position pair and its 25 kb block weights.
# Inputs  29c15 measured block profiles, 29r01 intronic lengths and 29r06 flags.
# Outputs 29_within_rna/historical/ refitted weights on both sides of
#         the decimal handoff, eligibility summaries and full block matrices.
# From research/R in mariner_env run
# Rscript 29_within_rna/historical/section_29r10a_historical_weights.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/historical/numeric_weights.R")
out <- "29_within_rna/historical"
tables <- "29_within_rna/tables"
profiles <- readRDS("29_coding/tables/profiles_initial_map30.rds")
d <- profiles$blocks
blocks <- fread(file.path(tables,"within_rna_blocks.tsv.gz"))
annotation <- fread(file.path(tables,"within_rna_annotation.tsv.gz"))
stopifnot(identical(d$block,blocks$block),identical(d$block,annotation$block))
filters <- c("all","opposite_annotation","exon","near_start","noncoding_check",
             "ac_peak","me3_peak","ub_peak")

# 29r10a.1  Refit the historical likelihood from the block measurements ----
# The main 29c16–17 calculation uses glm.fit. Here all nominations
# and covariates are rebuilt with those same R definitions. Repeat the
# numerical summation order, pivoted QR and IRLS settings of the first
# fit, then apply the single decimal handoff used for these weights.
pairs <- list(k36=original_pairs(profiles,"k36"),me1=original_pairs(profiles,"me1"))
print(pairs$k36[id==pairs$k36$id[1L]][1:4,.(id,split,high,low,unrounded,weight,maximum_smd)])
for (tag in names(pairs))
  write_precise(pairs[[tag]],file.path(out,paste0(tag,"_refitted_pairs.tsv.gz")))

# 29r10a.2  Restore length and competing-annotation restrictions ----
# The history differs from 29r04 only in arithmetic. Require the
# same admission rules and use both locations within each split.
model_weights <- sensitivity_weights <- list()
primary_support <- sensitivity_support <- list()
for (tag in names(pairs)) {
  for (limit in c(5000L,10000L,15000L)) {
    fit <- supported_positions(d,blocks,pairs[[tag]],limit,total_weight=original_sum)
    stopifnot(is.null(fit$failure))
    model_weights[[paste(tag,limit)]] <- fit$w
    primary_support[[paste(tag,limit)]] <- cbind(driver=tag,minimum_bp=limit,fit$support)
  }
  for (label in filters) {
    allowed <- if (label=="all") rep(TRUE,nrow(d)) else !annotation[[label]]
    fit <- supported_positions(d,blocks,pairs[[tag]],10000L,allowed,total_weight=original_sum)
    stopifnot(is.null(fit$failure))
    sensitivity_weights[[paste(tag,label)]] <- fit$w
    sensitivity_support[[paste(tag,label)]] <- cbind(driver=tag,exclude=label,fit$support)
  }
  stopifnot(identical(model_weights[[paste(tag,10000L)]],sensitivity_weights[[paste(tag,"all")]]))
}
saveRDS(model_weights,file.path(out,"primary_weights.rds"))
saveRDS(sensitivity_weights,file.path(out,"sensitivity_weights.rds"))
write_precise(rbindlist(primary_support),file.path(out,"within_rna_support.tsv"))
write_precise(rbindlist(sensitivity_support),file.path(out,"within_rna_restriction_support.tsv"))
cat("Saved",sum(vapply(pairs,nrow,1L)),"refitted pair weights and 22 block-weight matrices in",out,"\n")
