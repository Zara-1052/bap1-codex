# 61_state_mixture/section_61p_profile_matching.R
# After matching on normal accessibility, which adult ATAC contrasts remain?
# Unit: an element assigned a nonnegative weight within one side of a fixed comparison.
# Inputs: 61a elements, 61b bulk insertions, 61d source groups and reference profiles.
# Outputs: 61_state_mixture/tables/match_{reference,control,sensitivity}*.tsv.gz and *_weights.rds.
# Working directory: research/R
# Rscript 61_state_mixture/section_61p_profile_matching.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
experiments <- strsplit(Sys.getenv("ATAC_MATCH","reference,control,sensitivity"),",")[[1]]
normal <- setNames(lapply(series,function(s) readRDS(file.path(out,paste0("profiles_",s,".rds")))),series)
raw <- setNames(lapply(assays,bulk_counts),assays)
technical <- sequence_covariates(elements)
data.table::setDTthreads(1L)

# 1. Match the two sides of the normal-gain comparison on all 19 profiles
# in the female training series. Check which states remain different when
# the male atlas supplies the measurements at those same elements.
members <- matched_members(panels,"main","11")
i <- members$G_both
j <- members$G_neither
anchor <- eligible_sites(elements,"main")$anchor
profiles <- lapply(normal,relative_signal,anchor=anchor)
example <- match_options("reference")[1,]
fit <- fit_sites(profiles$F,technical,NULL,example,i,j,"overlap")
print(head(fit$terms))
print(fit$support)
print(profile_agreement(profiles$M,i,j,fit$wa,fit$wb)$range)
print(weighted_atac(elements,raw$end,i,j,fit$wa,fit$wb,"all")$summary)

# 2. Freeze these weights before using the mutant ATAC data. Under this
# test the common distant-site scale must cancel exactly in the ratio.
evaluate_rule <- function(rule,i,j,fit,meta,scaled) {
  effect <- weighted_atac(elements,scaled[[rule]],i,j,fit$wa,fit$wb,meta$bulk_test)
  unscaled <- log2(colSums(raw[[rule]][i,]*fit$wa))-log2(colSums(raw[[rule]][j,]*fit$wb))
  use <- meta$bulk_test=="all" | batch==meta$bulk_test
  direct <- mean(unscaled[use & mutant])-mean(unscaled[use & !mutant])
  stopifnot(abs(direct-effect$summary$effect)<1e-10)
  valid <- with(fit$support,min(ess_a,ess_b)>=15 && max(largest_a,largest_b)<=.15 &&
                            max_standardized_gap<.03)
  signals <- rbind(effect$a,effect$b)
  colnames(signals) <- bulk_names
  list(estimate=data.frame(meta,assay=rule,fit$support,adequate=valid,effect$summary,row.names=NULL),
       signal=data.frame(fit_id=meta$fit_id,assay=rule,side=c("a","b"),signals,row.names=NULL))
}

# 3. Compare three designs. The first separates normal training from testing.
# The second uses control ATAC in one collection to predict the other.
# The third changes the DNA screen, visibility, distance or denominator.
for (kind in experiments) {
  settings <- match_options(kind)
  current <- ""
  effects <- terms <- state_values <- library_values <- weights <- list()
  number <- 0L
  for (s in seq_len(nrow(settings))) {
    spec <- settings[s,]
    if (current!=spec$mode) {
      current <- spec$mode
      anchor <- eligible_sites(elements,current)$anchor
      profiles <- lapply(normal,relative_signal,anchor=anchor)
      scaled <- lapply(raw,relative_signal,anchor=anchor)
      controls <- control_means(scaled$end)
    }
    ids <- matched_members(panels,current,spec$split)
    stopifnot(identical(ids$anchor,which(anchor)))
    tests <- if (spec$distal) c(main_tests,distal_tests) else main_tests
    for (pair in tests) {
      number <- number+1L
      tag <- paste0(kind,"_",number)
      i <- ids[[pair[1]]]
      j <- ids[[pair[2]]]
      stopifnot(!length(intersect(i,j)))
      method <- if (pair[2]=="anchor") "fixed" else "overlap"
      fit <- fit_sites(profiles[[spec$train]],technical,controls,spec,i,j,method)
      meta <- data.frame(fit_id=tag,spec[setdiff(names(spec),"distal")],
        group=pair[1],comparison=pair[2],weighting=method,n_a=length(i),n_b=length(j),row.names=NULL)
      terms[[number]] <- data.frame(fit$terms,fit_id=tag,row.names=NULL)
      for (role in c("fit","test")) {
        sex <- if (role=="fit") spec$train else spec$test
        check <- profile_agreement(profiles[[sex]],i,j,fit$wa,fit$wb)
        state_values[[length(state_values)+1L]] <- data.frame(check$values,fit_id=tag,ref=sex,role=role)
        for (name in names(check$range)) meta[[paste0(role,"_max_",name)]] <- check$range[name]
      }

      # Preserve both arms of every fitted design. IDs remain zero-based.
      weights[[number]] <- data.frame(fit_id=tag,side=rep(c("a","b"),c(length(i),length(j))),
                                       id=c(i,j)-1L,weight=c(fit$wa,fit$wb))
      rules <- if (spec$bulk_test=="all" && spec$train=="both" && spec$classes=="states" &&
                   spec$context=="reference") assays else "end"
      for (rule in rules) {
        test <- evaluate_rule(rule,i,j,fit,meta,scaled)
        effects[[length(effects)+1L]] <- test$estimate
        library_values[[length(library_values)+1L]] <- test$signal
        if (rule=="end") cat(tag,pair,"effective n",round(fit$support$ess_a,1),round(fit$support$ess_b,1),
          "held-out granule range",round(meta$test_max_granule,4),"effect",round(test$estimate$effect,4),
          "adequate",test$estimate$adequate,"\n")
      }
    }
  }
  name <- file.path(out,paste0("match_",kind))
  write_precise(do.call(rbind,effects),paste0(name,".tsv.gz"))
  write_precise(do.call(rbind,terms),paste0(name,"_balance.tsv.gz"))
  write_precise(do.call(rbind,state_values),paste0(name,"_profiles.tsv.gz"))
  write_precise(do.call(rbind,library_values),paste0(name,"_libraries.tsv.gz"))
  saveRDS(do.call(rbind,weights),paste0(name,"_weights.rds"))
  cat("Saved",number,"fits with prefix",name,"\n")
}
