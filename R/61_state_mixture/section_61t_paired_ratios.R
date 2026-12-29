# 61_state_mixture/section_61t_paired_ratios.R
# Can the same two mixtures account for all within-library ratios simultaneously?
# Unit: a ratio of two panel means per animal. Optimization units are pairs of normal states.
# Inputs: 61i raw groups and 61q normal-matched contrasts.
# Outputs: 61_state_mixture/tables/paired_{primary,sensitivity}*.tsv and *.tsv.gz.
# Working directory: research/R
# Rscript 61_state_mixture/section_61t_paired_ratios.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/paired_constraints.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
matched <- readRDS(file.path(out,"heldout_inputs.rds"))
experiments <- strsplit(Sys.getenv("ATAC_PAIRED","primary,sensitivity"),",")[[1]]
data.table::setDTthreads(1L)

# 1. For a pair of profiles a and b and state weights c and m, the fold
# of their ratio equals (a'm)(b'c) / ((b'm)(a'c)). Each product becomes a
# linear form in the matrix Z = m c'. The design keeps the tested order.
spec <- specification(train="F")
classes <- model_states("states")
data <- paired_data(inputs,matched,spec,classes)
sets <- ratio_sets(spec)
example <- paired_design(data,sets$all)
print(data.frame(pair=example$names[1:6],example$observed[1:6,c("effect","se")]))
print(matrix(example$p[1,],length(classes),byrow=TRUE,dimnames=list(classes,classes))[1:4,1:4])

# 2. Relax the rank-one restriction. A positive certificate rules out
# every mixture pair. For an admitted matrix, check its rank and the error
# obtained from its margins before interpreting it as a possible pair.
for (experiment in experiments) {
  settings <- paired_settings(experiment)
  results <- proofs <- observations <- outer <- list()
  for (i in seq_len(nrow(settings))) {
    spec <- settings[i,]
    classes <- model_states(spec$classes)
    data <- paired_data(inputs,matched,spec,classes)
    sets <- ratio_sets(spec)
    for (scope in names(sets)) {
      meta <- data.frame(spec[c("train","reference","mode","split","assay","classes","origin","rule")],
                         scope=scope,row.names=NULL)
      design <- paired_design(data,sets[[scope]])
      fit <- solve_pairs(data,design,classes,spec$origin,spec$rule)
      k <- length(results)+1L
      results[[k]] <- data.frame(meta,fit$summary)
      if (nrow(fit$proof)) proofs[[length(proofs)+1L]] <- data.frame(meta,fit$proof,row.names=NULL)
      observations[[k]] <- data.frame(fit$observations,meta,row.names=NULL)
      outer[[k]] <- data.frame(meta,fit$outer,row.names=NULL)
      cat(experiment,k,spec$train,spec$classes,spec$origin,spec$rule,scope,
          "extra log2 error",fit$summary$extra_hi,"rank",fit$summary$rank,"\n")
    }
  }
  path <- file.path(out,paste0("paired_",experiment))
  tests <- do.call(rbind,results)
  write_precise(tests,paste0(path,".tsv"))
  write_precise(do.call(rbind,proofs),paste0(path,"_proof.tsv.gz"))
  write_precise(do.call(rbind,observations),paste0(path,"_observations.tsv.gz"))
  write_precise(do.call(rbind,outer),paste0(path,"_outer.tsv.gz"))
  cat(sum(!tests$compatible_outer),"of",nrow(tests),"systems excluded. Saved",path,"\n")
}
