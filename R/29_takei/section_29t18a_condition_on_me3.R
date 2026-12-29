# 29_takei/section_29t18a_condition_on_me3.R
# Within comparable normal H3K27me3 levels, does one mouse identify H3K27me2 differences in the other?
# Unit    One eligible representative H2AK119ub gain per 200 kb image region.
# Inputs  29t04 and 29t07 replicate summaries, 29t14a sites and fragment counts.
# Outputs 29_takei/tables/transfer/ takei_{stratified,allspots} assignments,
#         weights, exclusions and matched or unweighted support.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t18a_condition_on_me3.R

library(data.table)
setDTthreads(1L)
source("29_takei/conditional_profiles.R")
out <- transfer
sites <- image_sites("median","single")
counts <- site_counts(sites,"map30")
sites[,control_A:=rowMeans(counts[,9:10])]
sites[,control_B:=rowMeans(counts[,11:12])]
stopifnot(!anyDuplicated(sites$bin_id))

# 29t18a.1  Separate H3K27me2-only high spots in one image sample ----
# The fraction high in both channels answers a different question
# from the fraction high only in me2. Use H3K27me3 deciles before
# looking at either the second normal mouse or laboratory outcomes.
images <- normal_profiles(sites,"assigned")
example <- stratified_quarters(images[[1L]],"tri_di_only")
print(example[,.(n=.N,lower=low[1L],upper_cut=high[1L],
        low_group=sum(keep & !upper),high_group=sum(upper)),by=stratum][order(stratum)])
print(head(cbind(sites[,.(landmark,bin_id)],example,
                 other_mouse=images[[2L]]$tri_di_only)))

# 29t18a.2  Reverse the assigning and checking mouse ----
# Common support is evaluated separately for each measurement and
# image population. For every rule keep the identities before applying
# any weights so an exact tie can be inspected at the source.
for (population in names(population_names)) {
  prefix <- file.path(out,paste0("takei_",population_names[[population]],"_"))
  profiles <- normal_profiles(sites,population)
  assignment <- support <- weights <- failed <- diagnostics <- list()
  for (r in 1:2) for (label in names(spatial_choices)) {
    field <- spatial_choices[[label]]
    groups <- stratified_quarters(profiles[[r]],field)
    choice <- data.table(selection=label,assign_rep=r,checked_rep=3L-r)
    assignment[[length(assignment)+1L]] <- cbind(choice,sites[,.(landmark,bin_id)],groups,
        checked_value=profiles[[3L-r]][[field]])
    use <- which(groups$keep)
    high <- groups$upper[use]
    stratum <- groups$stratum[use]
    d <- sites[use]
    measured <- profiles[[r]][use]
    held <- profiles[[3L-r]][use]
    for (rule in conditional_rules) {
      stamp <- cbind(choice,rule=rule)
      design <- conditional_design(d,measured,stratum,field,rule)
      fit <- tryCatch(overlap_weights(high,design),BalanceFailure=function(e)e)
      if (inherits(fit,"BalanceFailure")) {
        failed[[length(failed)+1L]] <- cbind(stamp,n=nrow(d),reason=conditionMessage(fit))
        next
      }
      response <- assess_conditional(d,measured,held,field,fit,high,nrow(sites))
      support[[length(support)+1L]] <- cbind(stamp,response)
      weights[[length(weights)+1L]] <- cbind(d[,.(landmark,chrom,bin_id)],stamp,
                                    stratum=stratum,upper=fit$high,lower=fit$low)
      if (nrow(fit$balance)) diagnostics[[length(diagnostics)+1L]] <- cbind(stamp,fit$balance)
    }
  }
  accepted <- rbindlist(support)
  unsupported <- if (length(failed)) rbindlist(failed) else data.table(selection=character(),
     assign_rep=integer(),checked_rep=integer(),rule=character(),n=integer(),reason=character())
  print(accepted[rule=="conditional",.(selection,assign_rep,n_high,n_low,ess_high,ess_low,selected,checked)])
  write_precise(rbindlist(assignment),paste0(prefix,"assignments.tsv.gz"))
  write_precise(accepted,paste0(prefix,"support.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  write_precise(rbindlist(diagnostics),paste0(prefix,"balance.tsv"))
  write_precise(unsupported,paste0(prefix,"unsupported.tsv"))
  cat("Saved",nrow(accepted),"conditional tests for",population,"spots in",out,"\n")
}
