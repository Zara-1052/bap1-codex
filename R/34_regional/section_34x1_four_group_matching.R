# 34_regional/section_34x1_four_group_matching.R
# Can all four H3K36me2 and H2AK119ub extreme groups be made comparable?
# Unit  a bin in one corner of a grid defined by extreme fifths or thirds
# Inputs  34v1 regional DNA, chromatin, sequence and RNA
# Outputs  34_regional/tables/k36_balance_{design.rds,support.tsv,checks.tsv.gz,
#          weights.rds} and four_arm/*.rds including failed fits
# Working directory  research/R. Rscript 34_regional/section_34x1_four_group_matching.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/four_groups.R")
out <- "34_regional/tables"
folder <- file.path(out,"four_arm")
dir.create(folder, showWarnings = FALSE)
d <- raw_context(out)
chromosomes <- sort(unique(d$chrom),method = "radix")
for (ch in chromosomes[-1]) d[, (ch) := as.numeric(chrom == ch)]

# 34x1.1  Require increasingly close agreement across the four arms -------
# Hold sequence, coverage, chromosome, H2AK119ub level and pooled PC1
# fixed. Add control or pooled chromatin and RNA, then measured changes,
# selected second moments and opposite-batch adult DNA in turn.
sequence <- c(sequence_fields,context_fields,ub_level,"P12_ub_meanrank","adult_meanpc","P13_meanpc",chromosomes[-1])
history <- c(sequence,paste0("adult_",other_marks,"_meanrank"),"P12_ac_meanrank","P12_me3_meanrank",
    "cov_mean","cov_log","near_100_mean","near_500_mean","P12_total_baseline","P12_fraction_baseline")
changes <- c(history,pc_change,k36_change,early_pc,"P12_total_response","P12_fraction_response",
    "cov_change","cov_logfold","near_100_change","near_500_change",paste0("adult_",other_marks,"_response"))
squared <- c(ub_level,"adult_meanpc","P13_meanpc","P12_total_baseline","P12_fraction_baseline",
    "cov_mean","adult_k36me3_meanrank","adult_ac_meanrank","adult_me3_meanrank","log_nref","gc_frac")
for (field in squared) d[, (paste0(field,"_squared")) := standardize_groups(get(field))^2]
extended <- c(changes,paste0(squared,"_squared"))
designs <- list(sequence = sequence,history = history,changes = changes,extended = extended,
    batch1 = c(extended,"adult_total_control2","adult_fraction_control2"),
    batch2 = c(extended,"adult_total_control1","adult_fraction_control1"))

# 34x1.2  Inspect an individual design before solving --------------------
# Arms are HH, HL, LH, LL. Position in the first pair of arms denotes
# high H3K36me2, while the first and third share high H2AK119ub change.
classify <- function(x,nq,level) {
    u <- quantile_bins(x[[ub_change]],nq,FALSE)
    k <- quantile_bins(x[[level]],nq,FALSE)
    keep <- (u %in% c(1L,nq)) & (k %in% c(1L,nq))
    arm <- 1L + 2L*(k == 1L) + (u == 1L)
    data.table(x[, ..bed_keys],u,k,keep,arm = ifelse(keep,arm,NA_integer_))
}
example <- classify(d,5L,k36_level)
print(example[keep == TRUE, .N, by = .(arm,k,u)][order(arm)])
sample <- four_group_design(d[example$keep],example$arm[example$keep],sequence,ub_change,k36_level)
print(sample$matrix[1:4,1:10])

# 34x1.3  Retain decisions on overlap, including failed comparisons -------
# A failed constraint check leaves no biological estimate. Broader thirds
# are an explicit alternative population. They do not repair the fifths.
states <- c(pooled = k36_level,control = k36_control)
summaries <- checks <- weights <- memberships <- list()
for (nq in c(5L,3L)) for (tag in names(states)) {
    level <- states[[tag]]
    assignments <- classify(d,nq,level)
    memberships[[paste(nq,tag)]] <- assignments
    eligible <- d[assignments$keep]
    arm <- assignments$arm[assignments$keep]
    for (stage in names(designs)) {
        key <- data.table(n_quantiles = nq,mark = tag,balance = stage)
        id <- paste(nq,tag,stage,sep = "_")
        terms <- four_group_design(eligible,arm,designs[[stage]],ub_change,level)
        fit <- minimum_square_weights(terms$matrix,terms$target)
        saveRDS(fit,file.path(folder,paste0(id,".rds")))
        cat(id,fit$status,"maximum constraint error",fit$max_error,"duality gap",fit$gap,"\n")
        effective <- rep(0,4L)
        maximum <- 0
        if (fit$status == "ok") {
            result <- arm_balance(eligible,arm,terms,fit)
            effective <- result$effective
            maximum <- result$largest
            checks[[id]] <- cbind(key,result$diagnostics)
            weights[[id]] <- cbind(key,result$weights)
        }
        summaries[[id]] <- cbind(key,data.table(status = fit$status,max_error = fit$max_error,
                  ESS_HH = effective[1],ESS_HL = effective[2],ESS_LH = effective[3],ESS_LL = effective[4],
                  max_weight = maximum,gap = fit$gap,iterations = fit$iterations))
    }
}
support <- rbindlist(summaries)
print(support[, .(n_quantiles,mark,balance,status,ESS_HH,ESS_HL,ESS_LH,ESS_LL)])
saveRDS(list(designs = designs,membership = memberships),file.path(out,"k36_balance_design.rds"))
saveRDS(rbindlist(weights),file.path(out,"k36_balance_weights.rds"))
write_precise(support,file.path(out,"k36_balance_support.tsv"))
write_precise(rbindlist(checks),file.path(out,"k36_balance_checks.tsv.gz"))
cat("Saved four-arm weights, checks and solution statuses in",out,"\n")
