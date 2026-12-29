# 85_region_review/independent_models.R
# Compare models on identical positions. The four pilot animals
# include only males. Focus on the female DNA outcomes for the
# comparison across assays without donor overlap.
source("85_region_review/regional_measurements.R")
source("80_discordance/regional_ridge.R")

# Keep the subtraction order used for the disjoint study. The
# independent review in 85r01 took means over pools first.
disjoint_outcomes <- function(x) {
  total <- as.matrix(x[paste0("T",8:15)])
  h <- as.matrix(x[paste0("H",8:15)])
  m <- as.matrix(x[paste0("M",8:15)])
  share <- 100*h/(h+m)
  for (chem in c("T","share")) {
    d <- if (chem=="T") total else share
    change <- d[,5:8]-d[,1:4]
    stopifnot(max(abs(rowMeans(change)-x[[paste0("adult_",chem)]]))<1e-6)
    x[[paste0("F_",chem)]] <- rowMeans(change[,1:2])
    x[[paste0("M_",chem)]] <- rowMeans(change[,3:4])
  }
  x$F1_T <- x$T12-x$T8
  x$F1_share <- 100*(x$H12/(x$H12+x$M12)-x$H8/(x$H8+x$M8))
  x
}
# In addition to the two ubiquitin terms ask what each non-CG
# measurement contributes conditional on ubiquitin and conversely.
pilot_models <- function(remove_K36=FALSE) {
  reference <- read_design("raw")$models
  models <- list(none=reference$no_histone_U,Ub=reference$all)
  pairs <- list(data.frame(base="none",full="Ub",model="Ub"))
  extra <- list(pilot_em="emseq_CAC",pilot_wg="wgbs_CAC",pilots=c("emseq_CAC","wgbs_CAC"),
               CC=c("emseq_CC","wgbs_CC"),merged="all_CAC_diff",GST="adult_gst_response")
  for (name in names(extra)) {
    full <- paste0(name,"_U")
    models[[name]] <- c(models$none,extra[[name]])
    models[[full]] <- c(models$Ub,extra[[name]])
    pairs[[name]] <- data.frame(base=c(name,"Ub"),full=full,
                               model=c(paste0("Ub_after_",name),paste0(name,"_after_Ub")))
  }
  if (remove_K36) models <- lapply(models,function(v) v[!grepl("k36",v,fixed=TRUE)])
  targets <- if (remove_K36) c("F1_T","F1_share") else c("F_T","F_share","M_T","M_share")
  fields <- unique(unlist(models,use.names=FALSE))
  stopifnot(!any(targets %in% fields))
  list(models=models,comparisons=dplyr::bind_rows(pairs),targets=targets,fields=fields)
}
