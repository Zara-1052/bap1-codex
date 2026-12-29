# 68_amount/section_68nm05_paired_estimates.R
# How do H, H share and T differ across normal developmental trajectories?
# Unit: one level or slope, paired sample contrast or paired window contrast.
# Inputs: per-screen estimates and chromosome omissions from 68nm04.
# Outputs: tables/{core,laboratory,support,specificity}_{slopes,differences}.tsv.gz.
# Working directory: research/R
# Rscript 68_amount/section_68nm05_paired_estimates.R

suppressPackageStartupMessages(library(dplyr))
source("68_amount/split_contrasts.R")
comparisons <- strsplit(Sys.getenv("BAP1_NANO_STAGES",paste(names(stages),collapse=",")),",")[[1]]
data.table::setDTthreads(1L)

# 1. Follow the TET substrate slope in losses from CBM2 and CBM3
# to an equally weighted mouse mean, then compare against stability.
if ("core" %in% comparisons) {
  dyad <- read_fits("primary","dyad")
  by_window <- by_cohort(dyad)
  loss <- by_window$loss
  print(sapply(loss$mice$estimates,function(x) x["full","common TM",c("H","amount","composition","share_weighted")]))
  gap <- pair_estimates(loss$mice,by_window$stable$mice,same_support=FALSE)
  loss_minus_stable <- reported_slopes(gap,"loss_minus_stable","mice","primary","dyad")
  print(filter(loss_minus_stable,model=="common",predictor=="TM",
               outcome %in% c("H","amount","composition","share_weighted")))
}

# 2. Keep the two technical runs separate and report their individual
# results. Only the two mouse means are combined for a biological summary.
estimate_panels <- function(version,kind) {
  fits <- read_fits(version,kind)
  windows <- by_cohort(fits)
  effects <- contrasts <- list()
  for (group in names(windows)) {
    samples <- windows[[group]]
    for (sample in names(samples)) {
      x <- samples[[sample]]
      effects[[length(effects)+1L]] <- reported_slopes(x,group,sample,version,kind)
      if (sample %in% c(tech_ids,"CBM3_minus_CBM2")) next
      for (pair in window_pairs) {
        if (pair[1]!=group) next
        other <- windows[[pair[2]]][[sample]]
        if (is.null(other)) next
        delta <- pair_estimates(x,other,same_support=FALSE)
        label <- paste(pair,collapse="_minus_")
        contrasts[[length(contrasts)+1L]] <- reported_slopes(delta,label,sample,version,kind)
      }
    }
  }
  cat(version,kind,length(effects),"cohort results,",length(contrasts),"window comparisons\n")
  list(slopes=bind_rows(effects),differences=bind_rows(contrasts))
}

# 3. Distinguish evaluations on the complete laboratory grid from
# changing depth thresholds, masking rules, word controls and weights.
for (stage in comparisons) {
  support <- read.delim(gzfile(file.path(amount_tables,paste0(stage,"_support.tsv.gz"))))
  definitions <- unique(support[c("version","kind")])
  estimates <- Map(estimate_panels,definitions$version,definitions$kind)
  for (target in c("slopes","differences")) {
    result <- bind_rows(lapply(estimates,"[[",target))
    keys <- c("group","sample","version","kind","outcome","predictor","model")
    stopifnot(!anyDuplicated(result[keys]),all(is.finite(result$value)),
              all(result$lo<=result$value & result$hi>=result$value))
    path <- file.path(amount_tables,paste0(stage,"_",target,".tsv.gz"))
    write_precise(result,path)
    cat("Saved",nrow(result),"estimates in",path,"\n")
  }
}
