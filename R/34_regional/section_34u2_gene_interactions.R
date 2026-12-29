# 34_regional/section_34u2_gene_interactions.R
# Is the CA change at H2AK119ub-gaining genes larger in high H3K36me2?
# Unit  an independent assay library supplying one contrast among coding genes
# Inputs  34u1 gene and per-library measurements
# Outputs  34_regional/tables/gene_context_{3,5}.tsv.gz, gene_context_groups.rds,
#          gene_context_{contrasts,samples,others}.tsv
# Working directory  research/R. Rscript 34_regional/section_34u2_gene_interactions.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/axis_grid.R")
source("34_regional/gene_interaction.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "34_regional/tables"
inputs <- readRDS(file.path(out,"gene_context_measurements.rds"))
d <- inputs$genes
assays <- inputs$assays
contexts <- c("k36me2_level","k36me2_ctrl","k36me3_level")
clean <- !d$black & d$n_same == 0L
cohorts <- list(long = clean & d$width >= 50000L,clean = clean,all = d$analysis)
other <- c("CA_d_raw","CA_d_ols_lambda","CA_d_quantile","emseq_CAC_delta","wgbs_CAC_delta",
           "emseq_CC_delta","wgbs_CC_delta")

# 34u2.1  Compare long isolated genes, keeping the eight EM libraries -----
# Rank within the selected gene distribution. In high H3K36me2 genes
# compare the strongest and weakest H2AK119ub changes. Repeat in low
# H3K36me2 and test the difference between these two contrasts.
keep <- cohorts$long & d$ncg >= 10L
k <- quantile_bins(d$k36me2_level[keep],5L,FALSE)
u <- quantile_bins(d$ub_shift[keep],5L,FALSE)
groups <- gene_corners(k,u,5L)
print(vapply(groups,sum,0))
example <- gene_effect(assays$deep_CA$values[keep, ],assays$deep_CA$samples,groups)
print(example$libraries)
print(example$test)

# 34u2.2  Compare thirds, other mark definitions and other gene sets -----
# A clean gene here uses the pilot blacklist and same-feature overlap
# flags. Retain their original definition. Changing the H3K36 variable
# can change the membership even when the assay values stay fixed.
estimates <- observed <- values <- assignments <- list()
for (mode in names(cohorts)) {
    keep <- cohorts[[mode]] & d$ncg >= 10L
    eligible <- d[keep]
    cat(mode,nrow(eligible),"genes\n")
    for (grouping in contexts) for (nq in c(3L,5L)) {
        k <- quantile_bins(eligible[[grouping]],nq,FALSE)
        u <- quantile_bins(eligible$ub_shift,nq,FALSE)
        masks <- gene_corners(k,u,nq)
        key <- data.table(cohort = mode,grouping,n_quantiles = nq)
        counts <- data.table(genes = nrow(eligible),n_HH = sum(masks$HH),n_HL = sum(masks$HL),
                             n_LH = sum(masks$LH),n_LL = sum(masks$LL))
        label <- paste(mode,grouping,nq)
        assignments[[label]] <- data.table(row_index = which(keep),k,u)
        if (mode == "long" && grouping == "k36me2_level") {
            report <- eligible[, .(chrom,start,end,gene_id,name,ub_shift,k36me2_level,k36me2_shift,k36me2_ctrl,
                                   CA_d_raw,CY_d_raw,emseq_CAC_delta,wgbs_CAC_delta)]
            write_precise(cbind(report,k,u),file.path(out,paste0("gene_context_",nq,".tsv.gz")))
        }
        for (endpoint in names(assays)) {
            assay <- assays[[endpoint]]
            result <- gene_effect(assay$values[keep, ],assay$samples,masks)
            id <- paste(label,endpoint)
            estimates[[id]] <- cbind(key,outcome = endpoint,counts,result$test)
            values[[id]] <- cbind(key,outcome = endpoint,result$libraries)
        }
        # Alternate normalizations and the four-pair pilots supply only
        # group changes. Do not use these as replicate-level measurements.
        for (endpoint in other) {
            value <- eligible[[endpoint]]
            means <- vapply(masks,function(use) mean(value[use],na.rm = TRUE),0)
            difference <- means["HH"] - means["HL"] - means["LH"] + means["LL"]
            observed[[paste(label,endpoint)]] <- cbind(key,outcome = endpoint,
                                               as.data.table(as.list(means)),interaction = difference)
        }
    }
}
tests <- rbindlist(estimates)
print(tests[cohort == "long" & grouping == "k36me2_level" & n_quantiles == 5L,
           .(outcome,genes,U_shift_high_K,U_shift_low_K,interaction,lo,hi)])
saveRDS(assignments,file.path(out,"gene_context_groups.rds"))
write_precise(tests,file.path(out,"gene_context_contrasts.tsv"))
write_precise(rbindlist(values),file.path(out,"gene_context_samples.tsv"))
write_precise(rbindlist(observed),file.path(out,"gene_context_others.tsv"))
cat("Saved gene membership, sample contrasts and normalization checks in",out,"\n")
