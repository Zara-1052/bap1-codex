# 80_discordance/regional_predictions.R
# Match nested models before looking at prediction loss. A response
# is excluded from *every* predictor set in its family of comparisons.
source("80_discordance/regional_design.R")

prediction_sets <- function(mode,cohort,method,include_CAC=FALSE) {
  design <- read_design(mode)
  comparisons <- design$comparisons
  if (method=="linear") {
    outcomes <- if (cohort %in% c("all","local")) regional_targets else regional_targets[1:4]
    if (include_CAC) {
      stopifnot(cohort %in% c("all","local","outside"))
      outcomes <- setdiff(outcomes,"all_CAC_diff")
    }
    keep <- grepl("CAC",comparisons$model,fixed=TRUE)==include_CAC
  } else {
    stopifnot(method %in% regional_targets[1:3],cohort %in% c("all","local"),mode=="raw")
    outcomes <- method
    terms <- c("added_histone_U","added_U","added_u","added_acetylation","added_activity",
             "added_RNA","added_architecture","added_K36","added_both_U_after_early_DNA")
    if (method!="all_CAC_diff") terms <- c(terms,"added_CAC","added_both_U_after_CAC")
    keep <- comparisons$model %in% terms
  }
  pairs <- comparisons[keep, ]
  model_names <- sort(unique(c(pairs$base,pairs$full)),method="radix")
  models <- design$models[model_names]
  fields <- unique(unlist(models,use.names=FALSE))
  stopifnot(!any(outcomes %in% fields),all(lengths(models)>0L))
  list(outcomes=outcomes,models=models,fields=fields,pairs=pairs)
}

# The denominator is the variance about the full-panel mean. The
# chromosome jackknife holds this centering and the forecasts fixed.
# It measures changes in realized test loss on omitting a block.
compare_forecasts <- function(z,observed,estimates,pairs) {
  chr <- z$chr_n
  stopifnot(all(is.finite(observed)),setequal(unique(chr),1:19))
  by_chr <- function(v) {
    stopifnot(length(v)==nrow(z),all(is.finite(v)))
    as.numeric(rowsum(v,chr)[as.character(1:19),1])
  }
  region_loss <- vapply(estimates,function(y) by_chr((observed-y)^2),numeric(19))
  variance <- (observed-mean(observed))^2
  total <- sum(variance)
  partial <- by_chr(variance)
  stopifnot(total>0,all(total>partial))
  scores <- omitted <- list()
  for (i in seq_len(nrow(pairs))) {
    label <- pairs$model[i]
    reduced <- region_loss[,pairs$base[i]]
    extended <- region_loss[,pairs$full[i]]
    gain <- reduced-extended
    delta <- sum(gain)/total
    leave <- (sum(gain)-gain)/(total-partial)
    half <- 2.100922*sqrt(18*mean((leave-mean(leave))^2))
    scores[[label]] <- data.frame(comparison=label,n=length(observed),
        before=1-sum(reduced)/total,after=1-sum(extended)/total,
        delta,genome_lo=delta-half,genome_hi=delta+half,better=sum(gain>0))
    omitted[[label]] <- data.frame(comparison=label,chrom=autosomes,
             without_sse=reduced,with_sse=extended,sst=partial)
  }
  list(results=dplyr::bind_rows(scores),blocks=dplyr::bind_rows(omitted))
}
