# 29_marker_signals/section_29ms07_library_agreement.R
# How well do the two independent H3K27me1 halves agree before selecting summits?
# Unit    a measured library or split-specific score over the same 4,752 active gain sites
# Inputs  29ms05 common summit panel and count matrices
# Outputs 29_marker_signals/tables/ me1 quality, agreement and individual score tables for Bap1 and normal assays
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms07_library_agreement.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/independent_halves.R")
d <- marker_profiles()

# 29ms07.1  Check the eight Bap1 libraries and the separate normal cohort ----
# Library correlations use log2(CPM + 0.25) and tied average ranks.
# For comparison to a proxy, use individual counts and control or
# mutant plotted H3K27me1 heights. Normal samples always use control.
for (source_name in forecast_sources) {
  input <- marker_inputs(source_name)
  meta <- input$meta
  prefix <- forecast_prefix(source_name)
  quality <- agreement <- scores <- list()
  for (mode in forecast_modes) {
    values <- input$measurements[[mode]]
    counts <- values$n
    signal <- historical_log(values$rate+.25)
    rho <- cor(signal,method="spearman")
    colnames(rho) <- meta$key
    references <- vapply(seq_len(nrow(meta)),function(i) {
      ref <- if (meta$condition[i]=="mut") d$k27me1_m else d$k27me1_c
      cor(counts[,i],ref,method="spearman")
    },0)
    quality[[mode]] <- cbind(mode=mode,meta[,.(key,label,group=condition,rep,age)],
       mean_pairs=colMeans(counts),median_pairs=apply(counts,2L,median),zero=colSums(counts==0L),
       rho_to_bap_proxy=references,as.data.table(rho))

    # 29ms07.2  Contrast selection and validation using untouched libraries ----
    # A split selects either P63 or P78 for the Bap1 mark. For the
    # normal mark the first and second measurements at P12 and P94
    # exchange roles. The ages in these two comparisons differ.
    split <- measurement_halves(values$rate,source_name)
    scores[[mode]] <- split
    for (j in 1:2) for (field in names(split[[j]])) {
      chosen <- split[[j]][[field]]
      test <- split[[3L-j]][[field]]
      rank_corr <- function(v) cor(chosen,v,method="spearman")
      agreement[[length(agreement)+1L]] <- data.table(source=source_name,mode=mode,split=j-1L,
          score=field,rho=rank_corr(test),early=rank_corr(d$e_me3_d),adult=rank_corr(d$me3_d),
          K36=rank_corr(d$k36me2_change),RNA=rank_corr(d$held_rna))
    }
  }
  checks <- rbindlist(agreement)
  print(checks[mode=="map30"])
  write_precise(rbindlist(quality),paste0(prefix,"quality.tsv"))
  write_precise(checks,paste0(prefix,"agreement.tsv"))
  saveRDS(list(landmark=d$landmark,scores=scores),paste0(prefix,"scores.rds"))
  cat("Saved",nrow(checks),"split comparisons at",prefix,"\n")
}
