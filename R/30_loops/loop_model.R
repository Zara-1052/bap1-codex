# 30_loops/loop_model.R
# Common comparisons in 30d and 30e. Caller supplies the candidate coordinates,
# mask regions, control-first design and the ordered raw count columns.
#
# Input BED intervals are [start, end). The historical convention used start
# unchanged in GRanges for loops and Cre intervals. Only the blacklist was
# converted consistently. Return both arm flags, keeping excluded rows visible.
flag_loop_arms <- function(d, cre, blacklist, legacy_start = FALSE) {
    shift <- if (legacy_start) 0L else 1L
    artifacts <- GenomicRanges::reduce(c(
        GRanges(cre$V1, IRanges(cre$V2 + shift, cre$V3)),
        GRanges(blacklist$V1, IRanges(blacklist$V2 + 1L, blacklist$V3))
    ))
    left <- GRanges(d$chr1, IRanges(d$start1 + shift, d$end1))
    right <- GRanges(d$chr2, IRanges(d$start2 + shift, d$end2))
    autos <- paste0("chr", 1:19)
    data.table(autosome = d$chr1 %in% autos & d$chr2 %in% autos,
               first_mask = overlapsAny(left, artifacts),
               second_mask = overlapsAny(right, artifacts))
}

# Within one resolution, evaluate the Bap1 genotype effect on raw 3 by 3
# counts. Report the fitted rows, below-count exclusions and library scales.
# BH controls the family at this resolution within this age and selection rule.
fit_loop_counts <- function(pairs, sample_names, genotype, design, fdr_cutoff = .05) {
    counts <- as.matrix(pairs[, ..sample_names])
    stopifnot(all(counts >= 0), all(counts == round(counts)), identical(colnames(counts), rownames(design)))
    source_dge <- DGEList(counts, group = genotype)
    abundant <- filterByExpr(source_dge, group = genotype)
    eligible <- source_dge[abundant, , keep.lib.sizes = FALSE]
    normalized <- calcNormFactors(eligible, method = "TMM")
    dispersed <- estimateDisp(normalized, design, robust = TRUE)
    model <- glmQLFit(dispersed, design, robust = TRUE)
    treatment <- glmQLFTest(model, coef = 2)
    estimates <- topTags(treatment, n = Inf, sort.by = "none")$table
    out <- cbind(pairs[abundant], as.data.table(estimates))
    out[, direction := fcase(FDR >= fdr_cutoff, "non_significant",
                             logFC > 0, "up_in_mutant", default = "down_in_mutant")]
    list(tests = out, weak = pairs[!abundant], scales = normalized$samples,
         bcv = sqrt(dispersed$common.dispersion), counts = counts, keep = abundant)
}
