# 29_trimethyl/section_29tk05_position_effects.R
# Does matching H3K36me3 remove the K36me2 association with H3K27me3 inside genes?
# Unit    one gene's pair of high and low K36me2 positions, retained or omitted jointly
# Inputs  29tk01 gene peak flags, 29tk02 calibrated scores, 29tk04 assignments and 29c15–17 earlier block measurements
# Outputs 29_trimethyl/tables/ held marker checks, effective weights, library contrasts, estimates and intervals
# From research/R in mariner_env run
# Rscript 29_trimethyl/section_29tk05_position_effects.R

library(data.table)
setDTthreads(1L)
source("29_trimethyl/block_outcomes.R")
out <- "29_trimethyl/tables"
block <- readRDS(file.path(out,"blocks_profiles.rds"))
gene <- readRDS(file.path(out,"genes_profiles.rds"))$features
for (stage in c("initial","all")) {
  prefix <- file.path(out,paste0("tri_within_",stage,"_"))
  folder <- if (stage=="initial") study_tables else file.path(study_tables,"extension")
  data <- readRDS(file.path(folder,paste0("profiles_",stage,"_map30.rds")))
  d <- data$blocks
  peak <- gene$ever[match(d$id,gene$id)]
  stopifnot(!anyNA(peak),all(peak | !block$features$ever),all(d$block==block$features$block))
  prior <- orientation_weights(stage)
  design <- readRDS(paste0(prefix,"fits.rds"))
  draws <- chromosome_draws(d$chrom)
  assays <- list(k36me2=data$logs$k36,k36me3=block$values$intact,
                 k36me3_minus_A=block$values$A,k36me3_minus_B=block$values$B)
  weights <- checks <- references <- results <- list()
  for (i in seq_len(nrow(design$specs))) {
    # 29tk05.1  Combine positions across all 36 assignments ----
    # Pooled mass can occur on both sides of one block.
    # The mass per gene must be equal across the two sides.
    setting <- design$specs[i]
    selected <- lapply(design$assignments,function(x)x[[i]])
    if (any(vapply(selected,is.null,TRUE))) next
    pieces <- lapply(selected,pair_matrix,n=nrow(d))
    averaged <- Reduce("+",pieces)/36
    if (setting$adjust=="none") {
      base <- block_assignments(d,prior,setting$rule,setting$baseline)
      stopifnot(max(abs(averaged-base))<1e-10)
    }
    for (subset in c("all","no_peak")) {
      keep <- if (subset=="all") rep(TRUE,nrow(d)) else !peak
      w <- averaged
      w[!keep,] <- 0
      mass <- colSums(w)
      stopifnot(abs(diff(mass))<1e-10,min(mass)>.1)
      w <- sweep(w,2L,mass,"/")
      active <- which(rowSums(w)>0)
      n <- uniqueN(d$id[active])
      stamp <- cbind(setting,subset=subset,n=n,retained=mass[1L],tri_reuse=setting$adjust=="all_pairs")
      if (subset=="all") {
        stopifnot(n==1451L)
        weights[[i]] <- cbind(stamp,d[active,.(id,block)],high=w[active,1L],low=w[active,2L])
      }

      # 29tk05.2  Evaluate the K36 contrast on reserved animals ----
      # Average each pair's twelve validation rotations first.
      # Only 'all_pairs' reuses these animals for adjustment.
      checks[[length(checks)+1L]] <- cbind(stamp,validated(d,pieces,assays,keep,draws))
      levels <- paired_levels(data,w,setting$baseline,draws)
      base_key <- paste(setting$rule,setting$baseline,subset)
      if (setting$adjust=="none") references[[base_key]] <- levels

      # 29tk05.3  Compare library and chromosome uncertainty ----
      # Share is the within-gene fraction on the high side,
      # in percent. A zero total contributes 50. Ratio and
      # mean log compare the pooled blocks on log2 scales.
      results[[length(results)+1L]] <- genotype_comparisons(levels,cbind(stamp,comparison="absolute"))
      if (setting$adjust!="none")
        results[[length(results)+1L]] <- genotype_comparisons(levels,cbind(stamp,comparison="minus_previous"),
                                                               references[[base_key]])
    }
    cat(stage,i,"of",nrow(design$specs),"completed\n")
  }
  effects <- rbindlist(lapply(results,"[[","rows"),fill=TRUE)
  samples <- rbindlist(lapply(results,"[[","samples"))
  print(effects[rule=="sequence" & comparison=="absolute" & subset=="all" &
       outcome=="adult" & scale=="share",.(adjust,estimate,low,high,chr_low,chr_high)])
  write_precise(effects,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(checks),paste0(prefix,"validation.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  write_precise(samples,paste0(prefix,"samples.tsv.gz"))
}
cat("Saved held-pair checks and age-specific estimates in",out,"\n")
