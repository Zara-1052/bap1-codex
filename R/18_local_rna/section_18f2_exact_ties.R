# 18_local_rna/section_18f2_exact_ties.R
# When two fragment ratios are identical, can rounding alone count an increase?
# Unit    A matched pair in a log ratio of group mean fragment counts
# Inputs  18e–f measurements, membership and raw effects, plus 10c processed read depths
# Outputs 18_local_rna/tables/{summit_log_ties.tsv,effects_exact.tsv.gz}
#         and 18_local_rna/historical/effects.tsv.gz with the original arithmetic
# From research/R in mariner_env run   Rscript 18_local_rna/section_18f2_exact_ties.R

source("shared/formats.R")
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/summit_groups.R")
out <- "18_local_rna/tables"
hist <- "18_local_rna/historical"
dir.create(hist,showWarnings = FALSE)
sites <- readRDS(file.path(out,"summit_sites.rds"))
values <- readRDS(file.path(out,"summit_rna.rds"))
groups <- summit_groups(readRDS(file.path(out,"membership.rds")),sites)
native <- read.delim(file.path(out,"effects.tsv.gz"))
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
np <- reticulate::import("numpy",convert = FALSE)

# 18f2.1  Recover the original summation order for log ratios
# The original geometric means were formed in accession order. NumPy's
# elementary functions and row-major reduction reproduce its last bits.
qc <- read.delim("10_rna/tables/public_salmon_qc.tsv")
mapped <- read.delim(file.path(out,"bam_inputs.tsv"))
source_depth <- function(x) {
  depth <- np$asarray(as.numeric(x[order(meta$accession)]))
  normalizer <- reticulate::py_to_r(np$exp(np$mean(np$log(depth))))
  x/normalizer
}
meta$depth_factor <- source_depth(qc$processed_pairs[match(meta$public_name,qc$public_name)])
meta$mapped_factor <- source_depth(mapped$mapped_records[match(meta$public_name,mapped$sample)])
original_log <- function(counts,scale) {
  usable <- colSums(!is.na(counts))
  x <- scaled(counts,scale)
  x[is.na(x)] <- 0
  total <- array_from_file(np$sum(np$ascontiguousarray(x),axis = 0L))
  mean <- total/usable
  mean[is.na(mean) | mean <= 0] <- NA_real_
  array_from_file(np$log2(mean))
}

# 18f2.2  Verify equal ratios without using floating point signs
# For a log ratio of two mean counts, the library factor cancels. Group
# sizes also cancel between mutant and control. A tie is exactly
# gain_M × below_C = gain_C × below_M when all four sums are positive.
metrics <- c("total_core","total_core2kb","total_flank","total_far","total_core_distinct",
              "plus_core","minus_core","sense","antisense","out","in")
old <- fixed <- native
events <- list()
for (d in split(groups,list(groups$early,groups$late),drop = TRUE)) {
  masks <- summit_subsets(d)
  for (subset in names(masks)) {
    i <- d$index[masks[[subset]] & d$group == "R_gain"]
    j <- d$index[masks[[subset]] & d$group == "R_below"]
    if (!length(i) || !length(j)) next
    for (key in metrics) {
      first <- values[[key]][i, ,drop = FALSE]
      second <- values[[key]][j, ,drop = FALSE]
      a <- as.numeric(colSums(first,na.rm = TRUE))
      b <- as.numeric(colSums(second,na.rm = TRUE))
      lhs <- a[mut_col]*b[ctrl_col]
      rhs <- a[ctrl_col]*b[mut_col]
      stopifnot(all(lhs < 2^53),all(rhs < 2^53))
      tie <- which(lhs == rhs & lhs > 0)
      if (!length(tie)) next
      metric <- paste0(key,"_logmean")
      for (scale in c("size_factor","depth_factor","mapped_factor")) {
        row <- which(native$group == "gain_minus_below" & native$early == d$early[1] & native$late == d$late[1] &
                     native$subset == subset & native$normalization == scale & native$metric == metric)
        stopifnot(length(row) == 1L)
        z <- original_log(first,meta[[scale]])-original_log(second,meta[[scale]])
        delta <- z[mut_col]-z[ctrl_col]
        historical <- paired_effects(matrix(z,1,dimnames = list(metric,NULL)))
        old[row,names(historical)] <- historical
        # Set proven ties to zero before estimating the mean, t interval
        # and positive-pair count. Keep observed group levels unaltered.
        corrected <- delta
        corrected[tie] <- 0
        valid <- corrected[is.finite(corrected)]
        fixed$n_positive[row] <- sum(valid > 0)
        if (length(valid) >= 2L) {
          half <- qt(.975,length(valid)-1L)*sd(valid)/sqrt(length(valid))
          fixed[row,c("effect","lo","hi")] <- mean(valid)+c(0,-half,half)
        }
        events[[length(events)+1L]] <- data.frame(early = d$early[1],late = d$late[1],subset,metric,
          normalization = scale,pair = tie,gain_ctrl = a[ctrl_col[tie]],gain_mut = a[mut_col[tie]],
          below_ctrl = b[ctrl_col[tie]],below_mut = b[mut_col[tie]],product = lhs[tie],
          historical_delta = delta[tie],corrected_delta = 0,old_positive = old$n_positive[row],
          native_positive = native$n_positive[row],exact_positive = fixed$n_positive[row],
          effect_difference = fixed$effect[row]-old$effect[row],
          low_difference = fixed$lo[row]-old$lo[row],high_difference = fixed$hi[row]-old$hi[row])
      }
    }
  }
}
ties <- do.call(rbind,events)
print(ties)
cat(sum(old$n_positive != fixed$n_positive),"positive-pair counts corrected in",nrow(fixed),"rows\n")
readr::write_tsv(ties,file.path(out,"summit_log_ties.tsv"),num_threads = 1)
readr::write_tsv(old,file.path(hist,"effects.tsv.gz"),num_threads = 1)
readr::write_tsv(fixed,file.path(out,"effects_exact.tsv.gz"),num_threads = 1)
cat("Saved historical and corrected counts to",hist,"and",out,"\n")
