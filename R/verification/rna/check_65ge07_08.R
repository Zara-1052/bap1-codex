# Rscript verification/rna/check_65ge07_08.R in mariner_env from research/R.
source("verification/rna/exposure_checks.R")
checks <- list()
effects <- read_local("eligibility_count_sensitivity.tsv")
omissions <- read_local("opportunity_omissions.tsv")
cells <- subset(read_local("opportunity_strata.tsv.gz"),active)
groups <- paste(omissions$flag,omissions$outcome,omissions$strata,omissions$omitted)
cells$measurement <- match(paste(cells$id,cells$omitted),groups)
stopifnot(!anyNA(cells$measurement),!anyDuplicated(groups))
magnitudes <- read_local("../historical/printed_effects.tsv")
pools <- read_local("eligibility_pools.tsv")
for (label in c("initial","updated")) {
  old <- label=="initial"
  reference <- if (old) initial_check else updated_check
  x <- if (old) subset(effects,initial_version) else effects
  y <- if (old) magnitudes[1:12,] else magnitudes
  z <- if (old) omissions[1:640,] else omissions
  r <- reference("deletions.tsv")
  r <- r[r$branch=="release",setdiff(names(r),"branch")]
  estimates <- reference("strata.tsv.gz")
  estimates <- estimates[estimates$measurement<=nrow(r),]
  stratified <- cells[cells$measurement<=nrow(z),]
  checks[[paste(label,"all results")]] <- compare_local(paste(label,"all estimates and effective n"),
       x,reference("count_sensitivity_unrounded.tsv"),tol=1e-10)
  checks[[paste(label,"changes")]] <- compare_local(paste(label,"all means and intervals"),
       y,reference("magnitudes_unrounded.tsv"),tol=1e-10)
  checks[[paste(label,"deletions")]] <- compare_local(paste(label,"deletions"),z,r,tol=1e-10)
  checks[[paste(label,"weights")]] <- compare_local(paste(label,"cell counts and mass"),
       stratified,estimates,tol=1e-12)
}
checks$published <- compare_local("eligibility_count_sensitivity.tsv",print_fields(effects,10))
checks$changes <- compare_local("eligibility_magnitudes.tsv",print_fields(magnitudes,10))
checks$pools <- compare_local("eligibility_pools.tsv",print_fields(pools,10),
                 keys=c("sex","batch","flag","mark"))
checks$individual <- compare_local("individual pools",pools,updated_check("pools_unrounded.tsv"),
                      keys=c("sex","batch","flag","mark"))
checks$intervals <- compare_local("eligibility_pool_intervals.tsv")
local <- read_local("common_odds.tsv")
selection <- subset(effects,flag=="GST_local_clean_gain" & outcome=="edge_opposed" &
                     strata=="n_local_clean+width_bp+num_contexts")
checks$alternative <- compare_sheet(local[c("gain_pct","other_pct","odds","common","shared_groups")],
          data.frame(gain_pct=selection$pct_gain,other_pct=selection$pct_rest,odds=selection$mh_or,
                     common=selection$n_gain+selection$n_rest,shared_groups=selection$n_strata),"independent R MH")
finish_gst(checks,"e07_08")
