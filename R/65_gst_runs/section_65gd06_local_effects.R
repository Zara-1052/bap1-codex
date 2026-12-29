# 65_gst_runs/section_65gd06_local_effects.R
# Is a smaller GST–DNA association driven by the eligible gene set or the measurements?
# Unit    A local measurement population under one release and one averaging rule.
# Inputs  65gd05 matched symbols and local assignments, 65ge07 and 08 estimators.
# Outputs 65_gst_runs/tables/gene_releases/{local_estimates.tsv,
#         local_deletions.tsv,local_magnitudes.tsv,local_inputs_by_method.rds}.
# From research/R run
# Rscript 65_gst_runs/section_65gd06_local_effects.R

source("65_gst_runs/gene_releases.R")
source("65_gst_exposure/opportunity.R")
source("65_gst_exposure/local_effects.R")
populations <- release_table("local_inputs.rds")
methods <- list(character(),c("n_local_clean","width_bp","num_contexts"),
                            c("n_local_clean","width_bp","corrected_sites"))
marks <- c("mc_delta","hmc_delta","modc_delta")

# 1. The same February test should recover the restored 65ge10
# calculation. Then vary the annotation release or the GST universe
# without changing the DNA intervals or directional calls.
aug <- populations$aug
print(with(aug,table(gain_local,new_joint)))
unadjusted <- estimate_joint(aug,"gain_local","new_joint",methods[[1]])
balanced <- estimate_joint(aug,"gain_local","new_joint",methods[[3]])
print(unadjusted$effect)
print(balanced$effect)
print(head(subset(balanced$members,!included)))

# 2. Re-estimate common support, weight and chromosome variability in
# each population. Both versions of the CpG opportunity count matter
# because the older BED ended one base before the GTF span.
rows <- diagnostics <- means <- membership <- list()
for (name in names(populations)) {
  d <- populations[[name]]
  stopifnot(all(d$n_local_clean>0),all(d$corrected_sites>0))
  for (fields in methods) {
    y <- estimate_joint(d,"gain_local","new_joint",fields)
    effect <- y$effect
    method <- if (length(fields)) effect$strata else "all"
    id <- paste(name,method)
    rows[[id]] <- data.frame(table=name,method,n_bins=effect$n_strata,
        gain_joint=effect$gain_coord,gain_n=effect$n_gain,rest_joint=effect$rest_coord,
        rest_n=effect$n_rest,percent_gain=effect$pct_gain,percent_rest=effect$pct_rest,
        difference=effect$gap_pp,low=effect$lo,high=effect$hi,
        odds=effect$mh_or,odds_low=effect$mh_lo,odds_high=effect$mh_hi)
    diagnostics[[id]] <- data.frame(table=name,y$summary)
    membership[[id]] <- list(genes=y$members,counts=y$tables)
  }

  # 3. The continuous contrasts use the whole local set, with no
  # adjustment for width and no significance requirement on the DNA.
  for (mark in marks) {
    y <- effect_size(d,"gain_local",mark)
    effect <- y$summary
    id <- paste(name,mark)
    means[[id]] <- data.frame(table=name,effect)
    diagnostics_mean <- y$omitted
    membership[[id]] <- list(chromosome_deletions=diagnostics_mean)
    rows[[id]] <- data.frame(table=name,method=paste("mean",mark,"gain minus rest"),
          difference=effect$gap,low=effect$lo,high=effect$hi,gain_n=effect$gain_n,rest_n=effect$other_n)
  }
}
results <- as.data.frame(data.table::rbindlist(rows,fill=TRUE,use.names=TRUE))
print(subset(results,method %in% c("all","n_local_clean+width_bp+corrected_sites")))
write_precise(results,file.path(releases_dir,"local_estimates.tsv"))
write_precise(do.call(rbind,diagnostics),file.path(releases_dir,"local_deletions.tsv"))
write_precise(do.call(rbind,means),file.path(releases_dir,"local_magnitudes.tsv"))
saveRDS(membership,file.path(releases_dir,"local_inputs_by_method.rds"))
cat("Saved",nrow(results),"versions with all omitted-autosome comparisons in",releases_dir,"\n")
