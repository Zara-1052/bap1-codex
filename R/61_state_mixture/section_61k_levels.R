# 61_state_mixture/section_61k_levels.R
# How precisely can normal profiles match marker levels and genotype shifts?
# Unit: a marker group in a specified reference, measurement and mixture model.
# Inputs: 61i model inputs and the inequalities demonstrated in 61j.
# Outputs: 61_state_mixture/tables/absolute*, arithmetic.tsv.gz, marker_feasibility.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61k_levels.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
data.table::setDTthreads(1L)

# 1. Vary one assumption at a time. The pooled normal series is a sensitivity.
specs <- do.call(rbind,lapply(series,alternative_models))
restrictions <- data.frame(origin=c("free","dominant","adult","free"),fixed=c(FALSE,FALSE,FALSE,TRUE))
print(head(specs))
print(restrictions)

# 2. First examine absolute levels. A poor match here challenges interpreting
# fitted mixture weights as physical fractions, even if changes are consistent.
measurements <- c("panel_id","kind","name","number","base","case","effect","se","march","july")
level_fits <- function(d,classes,spec) {
  markers <- subset(d,kind!="target")
  summary <- weights <- predicted <- list()
  for (group in c("base","case")) for (free in c(FALSE,TRUE)) {
    k <- length(summary)+1L
    fit <- absolute_levels(markers,classes,group,free)
    meta <- data.frame(spec,group=group,free_scale=free)
    shares <- state_totals(fit$weights,classes)
    summary[[k]] <- data.frame(meta,error=fit$error,scale=sum(fit$weights),
      log_rmse=sqrt(mean(fit$residuals^2)),n=nrow(markers),
      worst=rownames(markers)[which.max(abs(fit$residuals))],t(shares),row.names=NULL)
    weights[[k]] <- data.frame(meta,state=classes,weight=fit$weights/sum(fit$weights),row.names=NULL)
    predicted[[k]] <- data.frame(d[measurements],meta,is_marker=d$kind!="target",
      predicted=as.vector(as.matrix(d[classes])%*%fit$weights),actual=d[[group]],row.names=NULL)
  }
  list(summary=do.call(rbind,summary),weights=do.call(rbind,weights),predicted=do.call(rbind,predicted))
}

# 3. A marker-specific scaling factor shared between genotypes cancels in
# ratios. Test exact point estimates, then marginal and simultaneous intervals.
marker_fits <- function(d,classes,spec) {
  markers <- subset(d,kind!="target")
  results <- list()
  for (rule in c("point","marginal","simultaneous")) for (j in seq_len(nrow(restrictions))) {
    origin <- restrictions$origin[j]
    fixed <- restrictions$fixed[j]
    model <- marker_model(markers,classes,origin,fixed,rule)
    fit <- minimum_slack(model)
    p <- separate_mixtures(fit$weights)
    difference <- state_totals(p$mutant,classes)-state_totals(p$control,classes)
    names(difference) <- paste0(names(difference),"_shift")
    results[[length(results)+1L]] <- data.frame(spec,rule=rule,origin=origin,fixed=fixed,
      n=nrow(markers),slack=fit$error,scale=sum(p$mutant),t(difference),row.names=NULL)
  }
  do.call(rbind,results)
}

# 4. The model rows use the same order for each atlas split. Keep all other
# observations so predicted values for withheld targets are also inspectable.
level <- curves <- arithmetic <- list()
for (i in seq_len(nrow(specs))) {
  spec <- specs[i,]
  rownames(spec) <- NULL
  d <- model_panels(inputs,spec)$d
  classes <- model_states(spec$classes)
  if (spec$classes=="states" && spec$markers=="all") {
    arithmetic[[length(arithmetic)+1L]] <- data.frame(d[measurements],spec,row.names=NULL)
  }
  level[[i]] <- level_fits(d,classes,spec)
  curves[[i]] <- marker_fits(d,classes,spec)
  cat(i,"of",nrow(specs),spec$train,spec$classes,spec$markers,spec$mode,spec$assay,
      "max extra log2 error",max(curves[[i]]$slack),"\n")
}
summaries <- do.call(rbind,lapply(level,"[[","summary"))
write_precise(summaries,file.path(out,"absolute.tsv"))
write_precise(do.call(rbind,lapply(level,"[[","weights")),file.path(out,"absolute_weights.tsv.gz"))
write_precise(do.call(rbind,lapply(level,"[[","predicted")),file.path(out,"absolute_profiles.tsv.gz"))
write_precise(do.call(rbind,arithmetic),file.path(out,"arithmetic.tsv.gz"))
write_precise(do.call(rbind,curves),file.path(out,"marker_feasibility.tsv"))
print(subset(summaries,mode=="main" & assay=="end" & group=="base" & train=="F" &
             classes=="states" & markers=="all",select=c(group,free_scale,error,worst)))
cat("Saved marker fits and alternative restrictions to",out,"\n")
