# 45_acquisition/section_45d_shortfall.R
# What fraction of the normal gain or loss is missing in mutants?
# Unit: mean developmental change over a group, with chromosome omissions.
# Inputs: 45a sample IDs, 45b chromosome totals.
# Outputs: 45_acquisition/tables/shortfall{,_pools,_contribution}.tsv.
# Working directory: research/R
# Rscript 45_acquisition/section_45d_shortfall.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/trajectories.R")
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
pools <- read.delim(file.path(tables,"libraries.tsv"))
totals <- readRDS(file.path(tables,"trajectory_totals.rds"))
data.table::setDTthreads(2L)
panels <- c("primary","all","five_depth","visible","mostly_hidden","ten_CG","no_gain","no_ring_ub",
            "ring_gain","ring_others","ub_gain","atac_gain","atac_loss")
contrasts <- list(c("gain10","loss10"),c("gain20","loss20"),c("gain30","loss30"),c("early30","adult30"))
measures <- c(grep("^(mc|hmc|total)_",names(totals),value=TRUE),pair_fields,
              "adult_trunc_loss","adult_trunc_gain","int_trunc_loss","int_trunc_gain","adult_down5","adult_up5")
by_group <- split(totals,paste(totals$panel,totals$group,totals$unit))

# 1. Keep the whole genome and all 19 omissions, in the same order in
# each group. A ratio is undefined when an omission removes every site.
observed <- function(panel,group,unit="tiles") {
  x <- by_group[[paste(panel,group,unit)]]
  if (is.null(x)) return(NULL)
  pieces <- split(x,paste(x$early,x$late))
  if (length(pieces)!=4L) return(NULL)
  estimates <- lapply(pieces,function(rows) {
    y <- fold_totals(rows,measures,unit)
    cbind(y$mean,n=y$counts[,unit])
  })
  if (any(vapply(estimates,function(y) min(y[,"n"])==0,TRUE))) return(NULL)
  estimates
}
average_folds <- function(x) Reduce("+",x) / 4
loss <- observed("primary","loss20")
normal <- average_folds(loss)
print(normal[1:3,c("total_normal","total_mut_age","total_interaction")])
cat("Normal loss missing",100*(1-normal[1,"total_mut_age"]/normal[1,"total_normal"]),"%\n")

# 2. Take the ratio of the two mean changes. If both chemical species
# followed a single proportional lag, their misfits would be zero.
shortfall <- function(means) {
  change <- means[,"total_normal"]
  if (any(abs(change)<1)) stop("Unstable denominator for the normal age change")
  ratio <- means[,"total_mut_age"] / change
  out <- cbind(missing_fraction=1-ratio,difference_points=means[,"total_mut_age"]-change)
  for (mark in c("mc","hmc")) {
    expected <- means[,paste0(mark,"_normal")] * ratio
    residual <- means[,paste0(mark,"_mut_age")] - expected
    extra <- cbind(expected,misfit=residual)
    colnames(extra) <- paste(mark,c("expected","misfit"),sep="_")
    out <- cbind(out,extra)
  }
  totals <- c("normal","mut_age","P12","adult","interaction","adult_ctrl","adult_mut","P12_ctrl","P12_mut")
  stages <- means[,paste0("total_",totals)]
  colnames(stages) <- totals
  cbind(out,stages,means[,as.vector(outer(stage_names,c("total","mc","hmc"),function(s,m) paste(m,s,sep="_")))])
}
estimates <- list()
for (panel in panels) {
  units <- if (panel %in% c("primary","all")) tile_units else "tiles"
  for (unit in units) {
    effects <- list()
    for (group in unlist(contrasts)) {
      values <- observed(panel,group,unit)
      if (is.null(values)) next
      effects[[group]] <- shortfall(average_folds(values))
    }
    for (pair in contrasts) {
      if (!all(pair %in% names(effects))) next
      a <- effects[[pair[1]]]
      b <- effects[[pair[2]]]
      # A gain and loss have opposite signs, so add their point errors.
      effects[[paste(pair[2],pair[1],sep="_minus_")]] <-
        cbind(b-a,point_asymmetry=b[,"difference_points"]+a[,"difference_points"])
    }
    for (group in names(effects))
      estimates[[length(estimates)+1L]] <- data.frame(panel,unit,group,genomic_interval(effects[[group]]))
  }
}
summary <- bind_rows(estimates)
print(filter(summary,panel=="primary",unit=="tiles",measure=="missing_fraction"))
write_precise(summary,file.path(tables,"shortfall.tsv"))

# 3. Each held-out pair appears twice when the opposite age assignment
# changes. Average those two uses and keep their observed range.
pairs <- list()
for (group in age_groups) {
  x <- observed("primary",group)
  for (stage in c("adult","P12")) for (sex in c("F","M")) for (ref in 1:2) {
    take <- if (stage=="adult") age_folds$late==ref else age_folds$early==ref
    value <- vapply(x[take],function(y) y[1,paste(stage,sex,sep="_")],numeric(1))
    id <- 8L*(stage=="adult")+2L*(sex=="M")+3L-ref
    stopifnot(pools$condition[id]=="control", pools$condition[id+4L]=="mutant")
    pairs[[length(pairs)+1L]] <- data.frame(group,stage,sex,held=3L-ref,ctrl=pools$sample_id[id],
              mut=pools$sample_id[id+4L],delta=mean(value),min_split=min(value),max_split=max(value))
  }
}
by_pool <- bind_rows(pairs)
joint <- inner_join(filter(by_pool,group=="gain20"),filter(by_pool,group=="loss20"),
    by=c("stage","sex","held","ctrl","mut"),relationship="one-to-one") %>%
  transmute(group="loss20_minus_gain20",stage,sex,held,ctrl,mut,delta=delta.y-delta.x)
write_precise(bind_rows(by_pool,joint),file.path(tables,"shortfall_pools.tsv"))

# 4. A small subset can have a large shift yet contribute little to the
# full population. Multiply by its share of windows within each assignment.
subsets <- c("ring_gain","ring_others","ub_gain","no_ring_ub","no_gain","atac_gain","atac_loss","ring_and_ub_gain")
features <- c("total_adult","total_interaction","int_trunc_loss","int_trunc_gain","adult_down5","adult_up5")
contribution <- function(x,base) {
  share <- x[,"n"]/base[,"n"]
  out <- cbind(window_fraction=share)
  for (feature in features) {
    weighted <- share*x[,feature]
    more <- cbind(weighted,weighted/base[,feature])
    colnames(more) <- paste0(feature,c("_contribution","_fraction"))
    out <- cbind(out,more)
  }
  out
}
impacts <- list()
for (group in c("gain20","loss20","early30","adult30")) {
  base <- observed("primary",group)
  for (panel in subsets) {
    x <- observed(panel,group)
    if (is.null(x)) next
    n <- vapply(x,function(y) y[1,"n"],numeric(1))
    all <- vapply(base,function(y) y[1,"n"],numeric(1))
    rates <- average_folds(Map(contribution,x,base))
    impacts[[length(impacts)+1L]] <- data.frame(panel,denom="primary",group,n_min=min(n),n_max=max(n),
        n_all_min=min(all),n_all_max=max(all),genomic_interval(rates))
  }
}
write_precise(bind_rows(impacts),file.path(tables,"shortfall_contribution.tsv"))
cat("Saved point and fractional changes in",tables,"\n")
