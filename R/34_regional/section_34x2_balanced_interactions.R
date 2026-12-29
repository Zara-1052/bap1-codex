# 34_regional/section_34x2_balanced_interactions.R
# Does the H3K36me2 interaction persist in comparable genomic regions?
# Unit  a weighted 25 kb region in one of four jointly balanced groups
# Inputs  34v1 context and 34x1 feasible weights
# Outputs  34_regional/tables/k36_balance_{effects.tsv,chromosomes.rds,draws.rds}
# Working directory  research/R. Rscript 34_regional/section_34x2_balanced_interactions.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/four_groups.R")
out <- "34_regional/tables"
d <- raw_context(out)
weights <- readRDS(file.path(out,"k36_balance_weights.rds"))
support <- fread(file.path(out,"k36_balance_support.tsv"))
selected <- support[status == "ok"]
id <- c("n_quantiles","mark","balance")
stopifnot(!anyDuplicated(weights,by = c(id,"chrom","start")))
print(support[, .N,by = .(n_quantiles,status)])
# A log ratio tests proportional rather than absolute CAC changes.
# Preserve undefined ratios. A pseudocount of 0.5 is in percentage points.
for (pseudo in c(0,.5)) {
    column <- if (pseudo == 0) "CAC_log" else "CAC_log5"
    denominator <- d$all_CAC_base + pseudo
    numerator <- denominator + d$all_CAC_diff
    ratio <- rep(NA_real_,nrow(d))
    good <- which(numerator > 0 & denominator > 0)
    ratio[good] <- log2(numerator[good] / denominator[good])
    d[, (column) := ratio]
}
d[full_n < 10L,full_total := NA_real_]
outcomes <- c(context_dna,"all_CAC_diff","far_CAC_diff","all_CC_diff","all_other_CA_diff","all_CTC_diff",
    "emseq_CAC","wgbs_CAC","wgc_delta_pool","P12_total_response","full_total","adult_gst_response",
    "all_CAC_base","all_CAC_mean","CAC_log","CAC_log5","adult_total_baseline","adult_fraction_baseline",
    "adult_total_batch1","adult_total_batch2","adult_total_control1","adult_total_control2",
    ub_change,k36_level,k36_control,pc_change,k36_change,ub_level,"cov_change","cov_mean")
draws <- rbind(rep(1,19L),chromosome_draws(1:19,n = 1500L,seed = 1054L))
saveRDS(draws,file.path(out,"k36_balance_draws.rds"))

# 34x2.1  Compare outcomes with measured support within each arm ----------
# A missing value removes its weight from the denominator of its own
# comparison. The denominator changes again for every chromosome draw.
aggregate_arm <- function(y,chrom,w) {
    known <- is.finite(y)
    y[!known] <- 0
    collapse <- function(values) {
        groups <- rowsum(values * w,chrom,reorder = FALSE)
        result <- matrix(0,19L,ncol(y),dimnames = list(autosomes,colnames(y)))
        result[as.integer(rownames(groups)), ] <- groups
        result
    }
    count <- collapse(known)
    total <- collapse(y)
    mass <- draws %*% count
    if (any(mass <= 0)) {
        print(which(mass <= 0,arr.ind = TRUE)[1L, ])
        stop("An arm has no observed support in a chromosome draw")
    }
    list(level = (draws %*% total)/mass, count = count, total = total)
}

# 34x2.2  Difference of differences on the fitted overlap population ------
# Repeat only when the model passed the original feasibility checks.
# Chromosomes are resampled with fixed weights, so this uncertainty does
# not include model selection, tuning or variation between animals.
effects <- records <- list()
for (i in seq_len(nrow(selected))) {
    key <- selected[i, ..id]
    q <- weights[key,on = id]
    rows <- d[q,on = .(chrom,start),which = TRUE]
    stopifnot(!anyNA(rows),all(q$weight >= 0),!anyDuplicated(rows))
    chromosome <- as.integer(sub("^chr","",q$chrom))
    y <- as.matrix(d[rows, ..outcomes])
    summaries <- list()
    for (arm in arm_names) {
        w <- q$weight * (q$arm == arm)
        stopifnot(abs(sum(w) - 1) < 1e-10)
        summaries[[arm]] <- aggregate_arm(y,chromosome,w)
    }
    estimate <- lapply(summaries,"[[","level")
    interaction <- estimate$HH - estimate$HL - estimate$LH + estimate$LL
    limits <- apply(interaction[-1L, ],2L,quantile,probs = c(.025,.975),names = FALSE)
    mass <- vapply(summaries,function(x) colSums(x$count),numeric(length(outcomes)))
    table <- data.table(key,outcome = outcomes,HH = estimate$HH[1, ],HL = estimate$HL[1, ],
        LH = estimate$LH[1, ],LL = estimate$LL[1, ],interaction = interaction[1, ],
        chrom_low = limits[1, ],chrom_high = limits[2, ],min_weight_kept = apply(mass,1L,min))
    # If control DNA from one batch was matched, show the total change
    # in the opposite batch only for the batch-specific outcome.
    if (startsWith(key$balance,"batch")) {
        table <- table[!startsWith(outcome,"adult_total_batch") | endsWith(outcome,key$balance)]
    }
    name <- paste(key$n_quantiles,key$mark,key$balance)
    effects[[name]] <- table
    records[[name]] <- lapply(summaries,function(x) x[c("count","total")])
    cat(name,nrow(table),"effects\n")
}
table <- rbindlist(effects)
print(table[mark == "pooled" & outcome %in% c("adult_total_response","all_CAC_diff"),
       .(n_quantiles,balance,outcome,interaction,chrom_low,chrom_high)])
saveRDS(records,file.path(out,"k36_balance_chromosomes.rds"))
write_precise(table,file.path(out,"k36_balance_effects.tsv"))
cat("Saved all feasible weighted contrasts and retained chromosome mass in",out,"\n")
