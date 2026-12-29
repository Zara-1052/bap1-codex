# 66_noncg/paired_windows.R
# Which windows can support the same-position sensitivity comparisons?
source("66_noncg/shared_non_cg.R")
source("66_noncg/feature_tables.R")
paired_fields <- c("row","chr","start","end","group","Fold","FDR","signal_ok","core_cre","core_artifact",
     "n_same","black_100k","cre_100k","nref","nref_200","nref_300","nref_500","nref_1000","ncg",
     "cg_coverage","GCpct","n_CAC","n_CTC","n_CC","cg_mc_log2fc","residual","block5M","overlap_gene",
     "overlap_K119ub","overlap_K119ub_up","overlap_K119ub_down","adult_mCG_diff","adult_hCG_diff",
     "adult_modCG_diff","adult_mCG_ctrl","adult_hCG_ctrl","adult_female_mCG_diff","adult_female_modCG_diff",
     "adult_ub_log","adult_ac_log","adult_atac_log","adult_me3_log","adult_k36me2_log","adult_gst_log",
     "adult_gst_diff","adult_gst_250724_log","adult_gst_250917_log","adult_gst_260404_log","P12_gst_log","P13_gst_log")

# Define populations before seeing the non-CG response. CpG absence is
# tested within the original sequence footprint, with separate radii for
# GST401. The independent CG-change restrictions require common support.
window_groups <- function(d, mark, require_401 = TRUE) {
    ref <- if (mark == "GST401") d$nref_200 else d$nref
    covered <- d$ncg >= 2L & d$cg_coverage >= .75
    keep <- d$signal_ok
    sets <- list(autosome_noncre = !d$core_cre, clean = keep,
          tight = keep & !d$black_100k & !d$cre_100k & d$n_same == 0L,
          CpGabsent = keep & ref == 0L, CpGlow = keep & ref >= 1L & ref <= 3L,
          CpGmoderate = keep & ref >= 4L & ref <= 10L, CpGhigh = keep & ref > 10L,
          GC40 = keep & d$GCpct < 40, GC40to50 = keep & d$GCpct >= 40 & d$GCpct <= 50, GChi = keep & d$GCpct > 50)
    if (mark %in% c("GST401","GSTbroad")) {
        sets$gene <- keep & d$overlap_gene > 0L
        sets$outside <- keep & d$overlap_gene == 0L
        sets$Cg_mCdown <- keep & covered & d$adult_mCG_diff < 0
        sets$Cg_mCup <- keep & covered & d$adult_mCG_diff > 0
        sets$Cg_mCstable1pp <- keep & covered & abs(d$adult_mCG_diff) <= 1
        sets$Cg_modCstable1pp <- keep & covered & abs(d$adult_modCG_diff) <= 1
        sets$Cg_modCstable1pp_mCstable1pp <- sets$Cg_mCstable1pp & sets$Cg_modCstable1pp
        sets$Cg_modCdown <- keep & covered & d$adult_modCG_diff < 0
        sets$UBnoOverlap <- keep & d$overlap_K119ub == 0L
        sets$UBnoDiff <- keep & d$overlap_K119ub_up + d$overlap_K119ub_down == 0L
        sets$UBdiffSmall <- keep & abs(d$adult_ub_log) < .25
        sets$UBopposed <- keep & d$adult_ub_log * d$Fold < 0
        sets$modest_marks <- sets$UBdiffSmall & abs(d$adult_ac_log) < .25 &
                    abs(d$adult_me3_log) < .25 & abs(d$adult_atac_log) < .25
    }
    if (mark == "GST401") {
        exact <- d$end - d$start == 401L
        if (require_401) {
            for (label in c("CpGabsent","CpGlow","CpGmoderate","CpGhigh")) sets[[label]] <- sets[[label]] & exact
            sets$exact401 <- keep & exact
        }
        sets$CpGabsent601 <- keep & d$nref_300 == 0L
        sets$CpGabsent1001 <- keep & d$nref_500 == 0L
        sets$CpGabsent2001 <- keep & d$nref_1000 == 0L
        sets$CpGabsent_UBnoDiff <- sets$CpGabsent & sets$UBnoDiff
        sets$sec56_CGincr <- keep & d$cg_mc_log2fc > 0
        sets$sec56_CGnotincr <- keep & d$cg_mc_log2fc <= 0
        sets$sec56_CGnotincr_CGp <- sets$sec56_CGnotincr & ref > 0
    }
    lapply(sets, function(mask) !is.na(mask) & mask)
}

# Aggregate integer supports and fractional sums before dividing. For
# a matched comparison the numerator is already a difference. Compute
# ratios after omitting each chromosome so its denominator is omitted too.
chromosome_rates <- function(n, amount, chr) {
    sums <- function(x) {
        values <- rowsum(x, chr)
        full <- matrix(0, 19L, ncol(x))
        full[as.integer(rownames(values)), ] <- values
        full
    }
    by_chrom <- sums(n)
    methyl <- sums(amount)
    total <- colSums(by_chrom)
    modified <- colSums(methyl)
    rate <- protected_percent(total, modified)
    leave <- protected_percent(-sweep(by_chrom, 2L, total), -sweep(methyl, 2L, modified))
    list(rate = rate, leave = leave, n = total)
}
paired_estimate <- function(n, amount, chr, aggregation) {
    block <- chromosome_rates(n, amount, chr)
    if (aggregation == "individual") {
        shift <- function(y) (y[, 3] + y[, 4]) / 2 - (y[, 1] + y[, 2]) / 2
        estimate <- shift(matrix(block$rate, nrow = 1L))
        omit <- shift(block$leave)
        eligible <- rowSums(n > 0L) == 4L
        locus <- shift(protected_percent(n[eligible, , drop = FALSE], amount[eligible, , drop = FALSE]))
        detail <- as.data.table(as.list(setNames(block$rate, pilot_mice)))
    } else {
        # Each of four cross-genotype mouse pairs gets equal weight in
        # the pooled contrast. Within a locus pool only the observed pairs.
        estimate <- mean(block$rate[between_groups])
        omit <- rowMeans(block$leave[, between_groups])
        pair_n <- n[, between_groups, drop = FALSE]
        eligible <- rowSums(pair_n) > 0L
        locus <- protected_percent(rowSums(pair_n), rowSums(amount[, between_groups, drop = FALSE]))[eligible]
        fields <- c("ctrl_3200_minus_3139","m3201_c3139","m3391_c3139","m3201_c3200",
                   "m3391_c3200","mut_3391_minus_3201","common4")
        detail <- as.data.table(as.list(setNames(block$rate, fields)))
        detail[, `:=`(n_common4_sites = block$n[7], n_common4_loci = sum(n[,7] > 0),
                min_paired_sites = min(block$n[between_groups]), max_paired_sites = max(block$n[between_groups]),
                n_pair_loci_all = sum(rowSums(pair_n > 0L) == length(between_groups)))]
    }
    se <- sqrt(18 / 19 * sum((omit - mean(omit))^2))
    row <- data.table(n_selected = nrow(n), n_chrom = uniqueN(chr), n_locus = sum(eligible),
          n_positive = sum(locus > 1e-7), n_zero = sum(abs(locus) <= 1e-7), n_negative = sum(locus < -1e-7),
          delta_pp = estimate, jack_chr_se = se, jack_chr_low = estimate - 1.96 * se,
          jack_chr_high = estimate + 1.96 * se, min_leave_chr = min(omit), max_leave_chr = max(omit),
          locus_mean_pp = mean(locus), locus_median_pp = median(locus))
    list(summary = cbind(row, detail), leave = omit)
}

# Apply a specified collection of site and region filters to one assay.
paired_sum <- function(x, labels) {
    y <- x[, , labels[1]]
    for (label in labels[-1]) y <- y + x[, , label]
    y
}
compare_groups <- function(d, mark, sets, method, individual, paired) {
    chr <- as.integer(sub("chr","",d$chr))
    cols <- (match(method, pilot_methods) - 1L) * 4L + 1:4
    summaries <- omitted <- list()
    for (name in names(contexts)) {
        count <- sum_context(individual$n, name)[, cols]
        amount <- sum_context(individual$m, name)[, cols]
        pair_n <- paired_sum(paired$n, contexts[[name]])
        pair_d <- paired_sum(paired$d, contexts[[name]])
        stopifnot(all(pair_n[,7] <= matrixStats::rowMins(count)))
        for (j in 1:6) stopifnot(all(pair_n[,j] <= pmin(count[,comparison[j,1]],count[,comparison[j,2]])))
        # Less frequent triplets were examined in three specified sets.
        chosen <- if (name %in% c("CAC","CC","CA","CTC")) sets else
                        sets[c("clean","autosome_noncre","CpGabsent")]
        for (group in c("up","down","invariant")) {
            selected <- d$group == group
            total <- sum(selected & !d$core_cre)
            for (label in names(chosen)) {
                rows <- which(selected & chosen[[label]])
                if (!length(rows)) next
                for (method_name in c("individual","matched_pair")) {
                    if (method_name == "individual") {
                        x <- count[rows, , drop = FALSE]
                        y <- amount[rows, , drop = FALSE]
                    } else {
                        x <- pair_n[rows, , drop = FALSE]
                        y <- pair_d[rows, , drop = FALSE]
                    }
                    effect <- paired_estimate(x, y, chr[rows], method_name)
                    info <- data.table(feature = mark, method, context = name, aggregation = method_name,
                                       subset = label, group = group, n_input = total)
                    id <- paste(name,group,label,method_name)
                    summaries[[id]] <- cbind(info, effect$summary)
                    omitted[[id]] <- cbind(info, data.table(omitted = 1:19, estimate = effect$leave))
                }
            }
        }
    }
    list(summary = rbindlist(summaries, fill = TRUE), omissions = rbindlist(omitted))
}
