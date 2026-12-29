# 34_regional/section_34v2_histone_context.R
# How does the H2AK119ub association differ with high versus low H3K36me2?
# Unit  one 25 kb interval with one or more measurable DNA outcomes
# Inputs  34v1 context25.rds and 34t2 joint grid
# Outputs  34_regional/tables/k36_{grid.tsv,effects.tsv,grid_chrom.tsv.gz,
#          groups.rds,draws.rds}
# Working directory  research/R. Rscript 34_regional/section_34v2_histone_context.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/mark_context.R")
out <- "34_regional/tables"
d <- raw_context(out)
definitions <- context_partitions()
# 'base' is the control rate. 'diff' is the mutant-minus-control change.
deep <- grep("^(all_|far_).*(_base|_diff)$",names(d),value = TRUE)
pilot <- c(paste0("emseq_",c("CAC","CA","CC","CTC")),paste0("wgbs_",c("CAC","CA","CC","CTC")))
endpoints <- c(context_dna,"full_total","adult_gst_response","P12_total_response","P12_fraction_response",
    ub_change,k36_level,k36_control,k36_change,pc_change,"adult_total_baseline","P12_total_baseline",
    "adult_fraction_baseline","cov_mean","cov_change",deep,pilot,"wgc_delta_pool")
save_chrom <- c(context_dna,"all_CAC_diff","all_CC_diff","emseq_CAC","wgbs_CAC","wgc_delta_pool")
stopifnot(!anyDuplicated(endpoints))
d[full_n < 10L,full_total := NA_real_]

# 34v2.1  Show the four corners of the primary grid first -----------------
# Level is the mean percentile over both genotypes. An H2AK119ub
# shift compares their mean percentiles. Each comparison uses just
# those bins measured for the outcome, with equal weight per bin.
k <- quantile_bins(d[[k36_level]],5L,FALSE)
u <- quantile_bins(d[[ub_change]],5L,FALSE)
arms <- gene_corners(k,u,5L)
initial <- rbindlist(lapply(arms,function(flag) d[flag, .(bins = .N,
    sum_pp = mean(adult_total_response),CAC_pp = mean(all_CAC_diff,na.rm = TRUE),
    GST_percentile = mean(adult_gst_response))]),idcol = "group")
print(initial)
print(initial[, (sum_pp[1] - sum_pp[2]) - (sum_pp[3] - sum_pp[4])])

# 34v2.2  Measure each contrast after resampling whole chromosomes ---------
# The contrast is (HH − HL) − (LH − LL). Reweight sums and counts before
# division. The same ordered draws apply to each signal and definition.
weights <- rbind(rep(1,19L),chromosome_draws(1:19,n = 3000L,seed = 337L))
saveRDS(weights,file.path(out,"k36_draws.rds"))
corner_values <- function(y, arms, chrom) {
    levels <- records <- list()
    for (name in names(arms)) {
        use <- arms[[name]] & is.finite(y)
        n <- tabulate(chrom[use],19L)
        sums <- rowsum(y[use],chrom[use],reorder = FALSE)
        total <- numeric(19)
        total[as.integer(rownames(sums))] <- sums[,1L]
        denominator <- weights %*% n
        stopifnot(all(denominator > 0L))
        levels[[name]] <- as.vector((weights %*% total)/denominator)
        records[[name]] <- data.table(k = if (startsWith(name,"H")) 5L else 1L,
            u = if (endsWith(name,"H")) 5L else 1L,chrom = autosomes,n,sum = total)
    }
    high <- levels$HH - levels$HL
    low <- levels$LH - levels$LL
    difference <- high - low
    limits <- quantile(difference[-1L],c(.025,.975),names = FALSE)
    list(estimate = data.table(n_bins = length(y),U_shift_high_K = high[1],U_shift_low_K = low[1],
             difference = difference[1],chrom_low = limits[1],chrom_high = limits[2]),by_chr = rbindlist(records))
}

# 34v2.3  Change the assay definition, the denominator or both ------------
# 'masked' recomputes the H2AK119ub grouping away from full ATAC
# peaks. 'shift' uses the H3K36me2 change instead of level. The split
# variants use alternate H2AK119ub libraries to define the fifths.
groups <- detail <- effects <- per_chrom <- list()
for (spec in names(definitions)) {
    use <- if (spec == "masked") d$full_n >= 10L & d$kept_bp >= 12500L else rep(TRUE,nrow(d))
    x <- d[use]
    markers <- definitions[[spec]]
    grid <- data.table(x[, ..bed_keys],k = quantile_bins(x[[markers[2]]],5L,FALSE),
                       u = quantile_bins(x[[markers[1]]],5L,FALSE))
    groups[[spec]] <- grid
    arms <- gene_corners(grid$k,grid$u,5L)
    chrom <- as.integer(sub("^chr","",x$chrom))
    for (outcome in endpoints) {
        y <- x[[outcome]]
        cells <- data.table(k = grid$k,u = grid$u,y)
        summary <- cells[, .(count = sum(is.finite(y)),mean = mean(y,na.rm = TRUE),median = median(y,na.rm = TRUE),
                     n_pos = sum(y > 0,na.rm = TRUE),n_gain_1 = sum(y > 1,na.rm = TRUE),
                     n_loss_1 = sum(y < -1,na.rm = TRUE)),by = .(k,u)]
        id <- paste(spec,outcome)
        detail[[id]] <- cbind(spec = spec,outcome = outcome,summary)
        compare <- corner_values(y,arms,chrom)
        effects[[id]] <- cbind(spec = spec,outcome = outcome,compare$estimate)
        if (outcome %in% save_chrom) per_chrom[[id]] <- cbind(spec = spec,outcome = outcome,compare$by_chr)
    }
    cat(spec,nrow(grid),"bins\n")
}
summary <- rbindlist(detail)
changes <- rbindlist(effects)
print(changes[outcome %in% c("adult_total_response","all_CAC_diff"), .(spec,outcome,difference,chrom_low,chrom_high)])
# Shared cells should also arise from the independent two-mark grouping.
previous <- fread(file.path(out,"joint_marks_grid.tsv"))[K_feature == k36_level]
setnames(previous,c("K_quintile","U_quintile"),c("k","u"))
overlap <- merge(summary[spec == "pooled"],previous,by = c("k","u","outcome"))
stopifnot(nrow(overlap) == nrow(previous),all(overlap$count == overlap$n),
          max(abs(overlap$mean.x - overlap$mean.y)) < 1e-8)
saveRDS(groups,file.path(out,"k36_groups.rds"))
write_precise(summary,file.path(out,"k36_grid.tsv"))
write_precise(changes,file.path(out,"k36_effects.tsv"))
write_precise(rbindlist(per_chrom),file.path(out,"k36_grid_chrom.tsv.gz"))
cat("Saved H3K36me2 grids, effects and chromosome counts in",out,"\n")
