# 80_discordance/section_80l_collection_precision.R
# Can having more adult collections explain a larger contribution of adult chromatin?
# Unit: a 25 kb bin with early and adult responses on multiple dates.
# Inputs: 80e–g registered dates, log changes, adjustment terms and DNA contrasts.
# Outputs: 80_discordance/tables/{date_precision.tsv.gz,date_models.rds,
# date_design.tsv,ub_residuals.rds}
# Working directory: research/R
# Rscript 80_discordance/section_80l_collection_precision.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/regional_design.R")
source("80_discordance/date_reliability.R")
source("shared/precision.R")
t <- model_input()
design <- read_design("raw")$models
targets <- regional_targets[1:4]
data.table::setDTthreads(1L)
roles <- read.delim(file.path(discord_tables,"collection_roles.tsv"))
adjustments <- c("model","omit_levels","RNA_PC_sequence")

# 1. Hold all other terms constant when comparing the P12 and
# adult changes in H2AK119ub. A separate assessment removes the
# levels of this mark or the other age-specific chromatin variables.
dates_for <- function(age,mark) {
  arm <- paste(age,mark,sep="_")
  which <- names(t)[startsWith(names(t),paste0(arm,"_date"))]
  stopifnot(length(which)==n_distinct(roles$collection[roles$arm==arm]))
  which
}
early <- dates_for("P12","ub")
adult <- dates_for("adult","ub")
print(roles %>% filter(arm %in% c("adult_ub","P12_ub")) %>%
      count(arm,date_id,collection,gt))
residuals <- remove_covariates(t,design$no_histone_U,early,adult,targets)
print(date_component(residuals$early))
print(date_component(residuals$adult))
print(date_comparison(residuals$early,residuals$adult,residuals$dna)[1:2, ])
saveRDS(list(location=t[c("chrom","start")],residuals=residuals),file.path(discord_tables,"ub_residuals.rds"))

# 2. For both marks and both spatial scales, project all outcomes
# and date signals on the same rows. Within-megabase calculations
# use the same 20-bin requirement as the regional prediction models.
settings <- models <- results <- list()
for (mark in c("ub","ac")) {
  early <- dates_for("P12",mark)
  adult <- dates_for("adult",mark)
  main <- if (mark=="ub") design$no_histone_U else design$no_acetylation
  omitted <- setdiff(main,paste0(c("adult_","P12_"),mark,"_level"))
  sparse <- omitted[!grepl("^(P12_|adult_)",omitted) | omitted %in% c("adult_meanpc","adult_change")]
  predictors <- list(model=main,omit_levels=omitted,RNA_PC_sequence=sparse)
  for (adjustment in adjustments) for (scope in c("all","local")) {
    controls <- predictors[[adjustment]]
    z <- region_cohort(t,scope,c(controls,early,adult),targets)
    fit <- remove_covariates(z,controls,early,adult,targets)
    name <- paste(mark,adjustment,scope)
    settings[[name]] <- data.frame(mark,adjustment,scope,n=nrow(z),rank=fit$rank,columns=fit$columns,
       early=paste(early,collapse=","),adult=paste(adult,collapse=","),controls=paste(controls,collapse=","))
    models[[name]] <- fit$coefficients

    # 3. Leave one autosome out of the residual comparisons. Then
    # omit each adult collection in turn, keeping all autosomes.
    # This is a precision sensitivity, not a change of perturbation age.
    tests <- list()
    for (omit in c("all",autosomes)) {
      i <- z$chrom!=omit
      tests[[omit]] <- date_comparison(fit$early[i,,drop=FALSE],fit$adult[i,,drop=FALSE],
                                       fit$dna[i,,drop=FALSE])
    }
    for (i in seq_along(adult)) {
      tests[[paste0("date",i-1L)]] <- date_comparison(fit$early,fit$adult[,-i,drop=FALSE],fit$dna)
    }
    results[[name]] <- bind_rows(tests,.id="omit") %>% mutate(mark=mark,adjustment=adjustment,scope=scope)
    cat(name,fit$rank,"estimated terms,",length(tests),"comparisons\n")
  }
}
estimates <- bind_rows(results)
print(filter(estimates,omit=="all",method=="adjusted",adjustment=="model",scope=="all") %>%
       select(mark,target,early_add,adult_add,extra_adult))
print(table(estimates$method,estimates$valid))
write_precise(estimates,file.path(discord_tables,"date_precision.tsv.gz"))
write_precise(bind_rows(settings),file.path(discord_tables,"date_design.tsv"))
saveRDS(models,file.path(discord_tables,"date_models.rds"))
cat("Saved",nrow(estimates),"variance comparisons in",discord_tables,"\n")
