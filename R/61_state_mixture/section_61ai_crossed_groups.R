# 61_state_mixture/section_61ai_crossed_groups.R
# Does the histone comparison differ between normal gains and losses of modified CG?
# Unit    A weighted site in one of four mutually exclusive label combinations.
# Inputs  61a sites, 61b counts, 61d panels and normal state profiles.
# Outputs 61_state_mixture/tables/crossed* group support, weights, intervals and normal limits.
# From research/R in mariner_env run   Rscript 61_state_mixture/section_61ai_crossed_groups.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
source("61_state_mixture/opposite_groups.R")
source("61_state_mixture/four_way_balance.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
anchor <- elements$clear & elements$away
relative <- relative_signal(bulk_counts(),anchor)
profiles <- setNames(lapply(series,function(s)
  relative_signal(readRDS(file.path(out,paste0("profiles_",s,".rds")))[,state_names],anchor)),series)
technical <- sequence_covariates(elements)
controls <- control_means(relative)
settings <- four_settings()
data.table::setDTthreads(1L)

# 1. Sites can pass both histone screens. Remove those intersections
# before comparing B (two increases) to A (acetylation loss) at both
# DNA trajectories, G (gain) and L (loss).
example <- opposing_groups(panels)
print(rbind(original=lengths(example),disjoint=lengths(separate_marks(example))))
print(four_contrasts)

# 2. Whiten and balance all four groups together on the training series.
# The unweighted case gives every included element the same weight in its group.
summaries <- support <- libraries <- results <- ranges <- normal <- saved <- list()
for (s in seq_len(nrow(settings))) {
  spec <- settings[s,]
  test <- unname(held_out[spec$train])
  id <- paste0("cross_",s)
  original <- opposing_groups(panels,"main",spec$split,spec$distal)
  groups <- separate_marks(original)
  joined <- unlist(groups,use.names=FALSE)
  stopifnot(!anyDuplicated(joined),identical(names(groups),colnames(four_contrasts)))
  selected <- profiles[[spec$train]][joined,]
  if (spec$method=="none") {
    weights <- lapply(groups,function(i) rep(1/length(i),length(i)))
    gap <- NA_real_
  } else {
    labels <- if (spec$method=="granule") granule_states else state_names
    features <- selected[,labels]
    if (spec$method %in% c("context","control")) {
      features <- cbind(features,technical[joined,],
        array_from_file(np_balance$log(array(selected[,"P63mat"]+.25))))
    }
    if (spec$method=="control") {
      control <- controls[[spec$control_train]][joined]
      features <- cbind(features,control,array_from_file(np_balance$log(array(control+.25))))
    }
    fit <- balance_four(features,groups)
    weights <- fit$weights
    gap <- fit$gap
  }

  # 3. Check the minimum effective support and single-site concentration.
  # Retain weak fits so the dependence on support is visible.
  n <- vapply(weights,function(w) 1/sum(w*w),0)
  largest <- vapply(weights,max,0)
  measure <- four_effects(elements,groups,weights,relative,spec$bulk_test)
  complete <- !is.null(measure$result)
  adequate <- complete && min(n)>=15 && max(largest)<=.15 && (spec$method=="none" || gap<.03)
  status <- data.frame(fit_id=id,spec,normal_test=test,min_ess=min(n),largest=max(largest),
                       gap=gap,adequate=adequate,complete=complete,row.names=NULL)
  summaries[[s]] <- status
  support[[s]] <- data.frame(fit_id=id,group=names(groups),n=lengths(groups),before=lengths(original),
                             ess=n,max_weight=largest,row.names=NULL)
  libraries[[s]] <- data.frame(fit_id=id,group=names(groups),measure$signal,row.names=NULL)
  if (complete) results[[id]] <- data.frame(status,measure$result,row.names=NULL)
  for (k in 1:4) saved[[paste(id,names(groups)[k],sep="/")]] <- list(ids=groups[[k]]-1L,weights=weights[[k]])
  for (role in c("fit","test")) {
    sex <- if (role=="fit") spec$train else test
    external <- four_ranges(profiles[[sex]],groups,weights,role)
    normal[[length(normal)+1L]] <- data.frame(external$profile,fit_id=id)
    ranges[[length(ranges)+1L]] <- data.frame(external$bounds,fit_id=id)
  }
  cat(id,spec$method,spec$train,"effective sizes",round(n,1),"adequate",adequate,"\n")
}
results <- as.data.frame(data.table::rbindlist(results,fill=TRUE,use.names=TRUE))
print(subset(results,split=="11" & !distal & method %in% c("none","states") & contrast=="interaction",
             select=c(train,method,min_ess,effect,lo,hi)))
write_precise(do.call(rbind,summaries),file.path(out,"crossed_fits.tsv"))
write_precise(do.call(rbind,support),file.path(out,"crossed_support.tsv"))
write_precise(do.call(rbind,libraries),file.path(out,"crossed_libraries.tsv"))
write_precise(do.call(rbind,normal),file.path(out,"crossed_normal.tsv.gz"))
write_precise(do.call(rbind,ranges),file.path(out,"crossed_ranges.tsv"))
write_precise(results,file.path(out,"crossed.tsv.gz"))
saveRDS(saved,file.path(out,"crossed_weights.rds"))
cat("Saved",nrow(results),"crossed-group contrasts to",out,"\n")
