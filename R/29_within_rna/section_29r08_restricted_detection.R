# 29_within_rna/section_29r08_restricted_detection.R
# Is the local RNA comparison robust to annotation and detection choices?
# Unit    One orientation, detection measure and exclusion at fixed intron length.
# Inputs  29r04 nomination and weights, 29r06 annotation and 29r07 probabilities.
# Outputs 29_within_rna/tables/within_rna_{distribution,restriction_support,
#         restriction_failures,restriction_samples} and block and gene contributions.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r08_restricted_detection.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
out <- "29_within_rna/tables"
d <- readRDS("29_coding/tables/profiles_initial_map30.rds")$blocks
rna <- rna_input(d,out)
annotation <- fread(file.path(out,"within_rna_annotation.tsv.gz"))
baseline <- fread(file.path(out,"within_rna_weights.tsv.gz"))
signals <- readRDS(file.path(out,"detection_inputs.rds"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
exclusions <- c("all","opposite_annotation","exon","near_start","noncoding_check",
                "ac_peak","me3_peak","ub_peak")
minimum <- 10000L
stopifnot(identical(annotation$block,d$block),identical(annotation$id,d$id))

# 29r08.1  Inspect the competing-annotation test at one pair ----
# Excluding a block on either arm removes the gene from this split.
# A different split can keep the same gene with two other positions.
pairs <- nominated_pairs(d,"k36")
keep <- !annotation$opposite_annotation
example <- supported_positions(d,rna$blocks,pairs,minimum,keep)
lost <- pairs[!example$retained & rna$blocks$intron_bp[h]>=minimum &
              rna$blocks$intron_bp[l]>=minimum]
print(head(lost[,.(id,split,high,low,opposite_high=!keep[h],opposite_low=!keep[l])]))
print(head(example$support))

# 29r08.2  Fit all supported restrictions, reporting the weakest split ----
# Require more than one fifth of the original assignment mass in
# every split. Recalculate the high and low weights separately for
# each exclusion and reuse them for all twenty outcome definitions.
results <- samples <- support <- failures <- weights <- contributions <- list()
for (assay in c("k36","me1")) {
  pairs <- nominated_pairs(d,assay)
  for (rule in exclusions) {
    stamp <- data.table(driver=assay,exclude=rule)
    allowed <- if (rule=="all") rep(TRUE,nrow(d)) else !annotation[[rule]]
    chosen <- supported_positions(d,rna$blocks,pairs,minimum,allowed)
    if (!is.null(chosen$failure)) {
      failures[[length(failures)+1L]] <- cbind(stamp,chosen$failure)
      next
    }
    w <- chosen$w
    if (rule=="all") {
      previous <- restore_positions(d,baseline[driver==assay & minimum_bp==minimum])
      stopifnot(max(abs(w-previous))<1e-9)
    }
    group <- gene_terms(d,w)
    support[[length(support)+1L]] <- cbind(stamp,chosen$support)
    weights[[length(weights)+1L]] <- cbind(compact_weights(d,w),stamp)
    cat(assay,rule,nrow(group$genes),"genes with minimum retained mass",min(chosen$support$retained),"\n")
    for (orientation in names(signals)) for (metric in names(signals[[orientation]])) {
      y <- signals[[orientation]][[metric]]
      id <- cbind(stamp,source=orientation,measure=metric)
      estimate <- position_effect(y,"difference",w,group,rna$samples,draws)
      levels <- rowMeans(crossprod(w,y))
      results[[length(results)+1L]] <- cbind(id,estimate$effects,
          upper_mean=levels[1L],lower_mean=levels[2L])
      samples[[length(samples)+1L]] <- cbind(estimate$samples,id)
      contributions[[length(contributions)+1L]] <- estimate$genes[,.(id,local_difference,mass)]
    }
  }
}

# 29r08.3  Separate probability points from log-density changes ----
# Detection measures compare percentages. The two logged outcomes are
# log2 units and use the specified count offsets. A higher relative
# contrast alone says nothing about the sign of the absolute change.
effects <- rbindlist(results)
failed <- if (length(failures)) rbindlist(failures) else
    data.table(driver=character(),exclude=character(),minimum=numeric(),reason=character())
print(failed)
print(effects[driver=="k36" & source=="opposite" & measure %in% c("logHalf","old_assigned_at_least_1"),
              .(exclude,measure,n_genes,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"within_rna_distribution.tsv"))
write_precise(rbindlist(support),file.path(out,"within_rna_restriction_support.tsv"))
write_precise(failed,file.path(out,"within_rna_restriction_failures.tsv"))
write_precise(rbindlist(samples),file.path(out,"within_rna_restriction_samples.tsv.gz"))
write_precise(rbindlist(weights),file.path(out,"restriction_weights.tsv.gz"))
write_precise(rbindlist(contributions,idcol="index"),file.path(out,"restriction_contributions.tsv.gz"))
cat("Saved",nrow(effects),"tests and individual sample values in",out,"\n")
