# 34_regional/section_34s4b_rna_matched_effects.R
# At similar measured RNA, how large are the remaining DNA differences?
# Unit  one biological library, with a separate mean for each weighted group
# Inputs  34s4a weights, 34d DNA pools, 34n2 pilots and 34p1 masked DNA
# Outputs  34_regional/tables/balance_RNA_{effects,samples}.tsv, plus stable_tail/
# Working directory  research/R. Rscript 34_regional/section_34s4b_rna_matched_effects.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
out <- "34_regional/tables"
d <- rna_inputs(out)
raw <- regional_libraries(d,out)
metadata <- fread(file.path(out,"multi25_metadata.tsv"),colClasses = c(batch = "character"))
pilot <- readRDS(file.path(out,"pilot_tests.rds"))
weights <- readRDS(file.path(out,"balance_RNA_weights.rds"))
support <- fread(file.path(out,"balance_RNA_support.tsv"))
positions <- readRDS(file.path(out,"balance_RNA_design.rds"))$keys
for (field in bed_keys) stopifnot(all(d[[field]] == pilot[[field]]),all(positions[[field]] == d[[field]]))
off_peak <- c("full_fraction","full_total","full_hmc","full_mc")
pilot_fields <- c("emseq_CAC","wgbs_CAC","wgc_delta_pool","evc_delta_pool")

# 34s4b.1  What is a high versus low difference in one measured library? -
# First take a weighted mean over regions. Then compare high and low
# group means within each DNA library. The regression estimates how
# much that difference changes between genotypes.
library_response <- function(samples,a,b) {
    values <- 100 * as.matrix(raw[,samples$track,with = FALSE])
    high <- as.vector(crossprod(a,values))
    low <- as.vector(crossprod(b,values))
    mutant <- samples$condition == "mut"
    effect <- function(x) mean(x[mutant]) - mean(x[!mutant])
    if (sum(mutant) > 2L) {
        fit <- regional_model(high - low,samples)
    } else {
        # A single batch has only two pools of each genotype.
        fit <- data.table(contrast = effect(high - low),se = NA_real_,lo = NA_real_,
                          hi = NA_real_,p = NA_real_,df = NA_real_)
    }
    list(stats = data.table(outcome = samples$mark[1],mean_high = effect(high),mean_low = effect(low),fit),
         by_sample = data.table(outcome = samples$mark[1],sample = samples$track,condition = samples$condition,
                                batch = samples$batch,sex = samples$sex,high,low))
}
example <- weights$P_within_U5_rna
adults <- metadata[stage == "adult" & mark == "hmc"]
print(library_response(adults,example[,"high"],example[,"low"]))

# 34s4b.2  Use the same weights for the pilot and off-peak comparisons ----
# Their measurements span both batches. Leave them out of the two
# single-batch contrasts. Normalize over the support of each outcome.
weighted_subset <- function(label,a,b) {
    if (label %in% off_peak) {
        y <- d[[label]]
        include <- is.finite(y) & d$full_n >= 10L
    } else {
        y <- pilot[[label]]
        include <- is.finite(y)
    }
    high <- weighted.mean(y[include],a[include])
    low <- weighted.mean(y[include],b[include])
    data.table(outcome = label,mean_high = high,mean_low = low,contrast = high - low,
               se = NA_real_,lo = NA_real_,hi = NA_real_,p = NA_real_,df = NA_real_)
}
for (column in c("high","high_tail")) {
    estimates <- readings <- list()
    for (i in seq_len(nrow(support))) {
        test <- support$test[i]
        mode <- support$mode[i]
        key <- paste(test,mode,sep = "_")
        w <- weights[[key]]
        a <- w[,column]
        b <- w[,"low"]
        single_batch <- startsWith(mode,"dna_")
        for (endpoint in dna_marks) {
            samples <- metadata[stage == "adult" & mark == endpoint]
            if (single_batch) samples <- samples[batch == sub("dna_batch","",mode)]
            values <- library_response(samples,a,b)
            id <- paste(key,endpoint)
            estimates[[id]] <- cbind(test = test,mode = mode,values$stats)
            readings[[id]] <- cbind(test = test,mode = mode,values$by_sample)
        }
        if (!single_batch) for (label in c(off_peak,pilot_fields)) {
            estimates[[paste(key,label)]] <- cbind(test = test,mode = mode,weighted_subset(label,a,b))
        }
    }
    destination <- if (column == "high") out else file.path(out,"stable_tail")
    effects <- rbindlist(estimates)
    print(effects[outcome == "hmc" & test == "P_within_U5", .(mode,contrast,lo,hi)])
    write_precise(effects,file.path(destination,"balance_RNA_effects.tsv"))
    write_precise(rbindlist(readings),file.path(destination,"balance_RNA_samples.tsv"))
    cat("Saved RNA-matched regional effects and sample summaries in",destination,"\n")
}
