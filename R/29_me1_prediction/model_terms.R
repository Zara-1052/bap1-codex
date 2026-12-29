# 29_me1_prediction/model_terms.R
# Variables available for each response, population and assay
# version. The return value lists each fit and its target column.
source("29_me1_prediction/assay_inputs.R")
gene_scopes <- c("long","short","measured","p12_ctrl_long","unselected_long")
block_scopes <- c("within","within_inner")
expressed_scopes <- c("long","short","p12_ctrl_long")
fitted_scopes <- c("long","short","measured")
subset_scopes <- c("long","within_inner")
prediction_targets <- function(scope) {
  tests <- data.table(outcome="adult",version="pooled")
  if (scope %in% fitted_scopes) tests <- rbind(tests,list("adult","fit"))
  if (scope %in% expressed_scopes) tests <- rbind(tests,list("RNA","pooled"))
  if (scope %in% subset_scopes) tests <- rbind(tests,data.table(outcome="adult",version=c("A","B")))
  tests[,scope:=scope]
  tests
}

# A gene model can use gene length, the retained fraction and
# RNA. The within-gene regressions subtract a separate mean in
# every gene, removing those constant terms from the design.
prediction_terms <- function(scope,target,version,phase) {
  within <- scope %in% block_scopes
  adult <- target=="adult"
  expressed <- scope %in% expressed_scopes
  split <- version %in% names(halves)
  additional <- versions[[phase]]
  valid <- prediction_targets(scope)
  stopifnot(any(valid$outcome==target & valid$version==version))
  genomic <- c("GC","CG","hidden","ln_clean")
  if (within) {
    genomic <- c(genomic,"midpoint")
    if (scope=="within") genomic <- c(genomic,"first","last")
  } else genomic <- c(genomic,"ln_bp","fraction")
  if (expressed) genomic <- c(genomic,"p12_RNA_ctrl",if (adult) "adult_RNA_ctrl")
  early <- c("early_ctrl","early_effect",if (expressed) "early_lfc")
  baseline <- character()
  endpoint <- if (adult) "adult_effect" else "adult_lfc"
  if (split) {
    # Reserve the opposite half of adult me3 for matching
    # initial levels. The response uses this half alone.
    baseline <- paste0(if (within) "adult_ctrl_" else "adult_baseline_",opposite[[version]])
    endpoint <- paste0("adult_effect_",version)
  }
  if (version=="fit") endpoint <- "adult_fit"
  if (!adult) baseline <- "adult_ctrl"
  me1 <- if (version=="fit") "me1_fit" else "me1_effect"
  k36 <- "k36_effect"
  activity <- c("ac_ctrl","ac_effect")
  if ("ub" %in% additional) activity <- c(activity,"ub_ctrl","ub_effect")
  if (adult && expressed) activity <- c(activity,"adult_lfc")
  if (!adult) activity <- c(activity,"adult_effect")
  controls <- c(genomic,baseline,"early_ctrl","ac_ctrl","me1_ctrl","k36_ctrl",
                if ("ub" %in% additional) "ub_ctrl")
  response <- c(genomic,baseline,early,activity)
  core <- c(response,"me1_ctrl","k36_ctrl")
  models <- list(me1=me1,k36=k36,both=c(me1,k36),genomic=genomic,controls=controls,
       control_me1=c(controls,me1),control_k36=c(controls,k36),control_both=c(controls,me1,k36),
       response=response,core=core,core_me1=c(core,me1),core_k36=c(core,k36),complete=c(core,me1,k36))
  if ("normal" %in% additional) {
    reference <- c(core,"normal_ctrl","normal_effect")
    models <- c(models,list(reference=reference,reference_me1=c(reference,me1),
                 reference_k36=c(reference,k36),reference_complete=c(reference,me1,k36)))
  }

  # RNA and adult chromatin were measured at the same stage.
  # Compare models without the simultaneous RNA change, then
  # restrict the K36 measurements or the me1 collection date.
  if (adult && expressed) {
    models$no_rna <- setdiff(core,"adult_lfc")
    models$no_rna_both <- c(models$no_rna,me1,k36)
  }
  if (expressed && !split) {
    models$early <- c(genomic,early)
    for (name in c("males","females","drop4")) {
      first <- c(setdiff(core,"k36_ctrl"),paste0("k36_ctrl_",name))
      models[[paste0("restricted_",name)]] <- c(first,me1,paste0("k36_effect_",name))
    }
  }
  if (!split) for (half in names(halves)) {
    date <- core
    date[date=="me1_ctrl"] <- paste0(if (within) "me1_ctrl_" else "me1_baseline_",half)
    models[[paste0("date_",half)]] <- c(date,k36,paste0("me1_effect_",half))
  }
  for (fields in models) stopifnot(!anyDuplicated(fields),!endpoint %in% fields)
  list(models=models,endpoint=endpoint)
}

# Each parent and child use the same rows, outcome and folds.
# A positive difference means less error in the larger fit.
nested_models <- function(models) {
  candidates <- list(me1="both",k36="both",genomic="controls",
    controls=c("control_me1","control_k36","control_both"),response="core",
    core=c("core_me1","core_k36","complete","reference"),core_me1="complete",core_k36="complete",
    reference=c("reference_me1","reference_k36","reference_complete"),
    reference_me1="reference_complete",reference_k36="reference_complete",complete="reference_complete",
    no_rna="no_rna_both",no_rna_both="complete")
  tests <- rbindlist(lapply(names(candidates),function(name)data.table(reduced=name,full=candidates[[name]])))
  tests <- tests[reduced %in% names(models) & full %in% names(models)]
  for (i in seq_len(nrow(tests))) {
    small <- models[[tests$reduced[i]]]
    larger <- models[[tests$full[i]]]
    stopifnot(all(small %in% larger),length(small)<length(larger))
  }
  tests
}
