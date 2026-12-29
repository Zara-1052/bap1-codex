# 45_acquisition/section_45af_history_balance.R
# What remains of the normal loss-minus-gain difference after matching independent profiles?
# Unit: a 500 bp tile within a stratum, evaluated using one sex and age assignment.
# Inputs: 45p calibrated strata, 45ae full histories, 01a pool order.
# Outputs: 45_acquisition/tables/history_{support.tsv,by_pool.tsv.gz,omissions.rds,
# members.tsv.gz} and conditional_weights.rds
# Working directory: research/R
# Rscript 45_acquisition/section_45af_history_balance.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/history_estimates.R")
source("shared/precision.R")
source("shared/age_effects.R")
tables <- "45_acquisition/tables"
x <- readRDS(file.path(tables,"full_panel.rds"))
assignments <- readRDS(file.path(tables,"age_weights.rds"))
pools <- dna_pools()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
studies <- c("common","atlas","region")
saved_models <- c("strata","both_ages","control","all_changes")

# 1. The normal direction came from a separate set of lab controls.
# Retain the old fine stratum ID but recompute the initial mass after
# requiring the wider window, coverage and relevant covariates.
key <- function(z) paste(z$chrom,z$start)
roster <- filter(assignments,wide)
roster$id <- match(key(roster),key(x))-1L
stopifnot(!anyNA(roster$id),!anyDuplicated(key(x)))
one <- filter(roster,early==1,late==1,held_sex=="F")
first <- x[one$id+1L, ]
ok <- history_support(first,"common")$valid
measurement <- held_sex_measurements(first,1,1,"F",pools)
model <- history_models("common")$normal
demo <- stratified_overlap(first[ok,model],one$arm[ok]=="loss",one$stratum[ok])
print(demo$diagnostics)
print(demo$weights%*%as.matrix(measurement[ok,c("total_adult_ctrl","total_adult","hmc_adult")]))
print(head(one[which(ok)[!demo$included],c("chrom","start","stratum","arm")]))

# 2. Change only the adjustment within one study. Fitting response
# covariates can condition on consequences of the mutation. Keep these
# fits separate from matches using only earlier and control information.
fit_assignment <- function(q) {
  early <- q$early[1]
  late <- q$late[1]
  sex <- q$held_sex[1]
  frame <- x[q$id+1L, ]
  loss <- q$arm=="loss"
  stopifnot(!anyDuplicated(q$id),all(loss==frame[[paste0("loss",early,late)]]))
  observed <- held_sex_measurements(frame,early,late,sex,pools)
  rows <- weights <- quality <- refits <- eligibility <- list()
  for (study in studies) {
    support <- history_support(frame,study)
    i <- which(support$valid)
    candidates <- frame[i, ]
    response <- as.matrix(bind_cols(observed[i,readout],candidates[support$required]))
    models <- history_models(study)
    for (name in names(models)) {
      vars <- models[[name]]
      fit <- stratified_overlap(candidates[vars],loss[i],q$stratum[i])
      tag <- data.frame(study,model=name,early,late,held_sex=sex)
      idx <- length(quality)+1L
      quality[[idx]] <- data.frame(tag,fit$diagnostics)
      if (name=="strata") {
        keep <- rep(FALSE,nrow(frame))
        keep[i] <- fit$included
        eligibility[[study]] <- data.frame(study,q[c("id","early","late","held_sex","arm","stratum")],
           complete=support$known,depth=frame$external_n>=3L,keep)
      }
      # Hold fitted weights fixed in each genomic omission. The effect
      # direction is normal loss minus normal gain for mutant minus control.
      calculated <- weighted_omissions(response,fit$weights,candidates$chrom)
      for (group in names(calculated)) {
        k <- length(rows)+1L
        rows[[k]] <- data.frame(tag,group,as.list(calculated[[group]][1, ]))
        refits[[k]] <- calculated[[group]]
      }
      if (study=="common" && name %in% saved_models)
        weights[[name]] <- data.frame(tag,id=q$id[i],loss=loss[i],weight=colSums(fit$weights))
    }
  }
  cat(early,late,sex,length(quality),"fits\n")
  list(quality=bind_rows(quality),rows=bind_rows(rows),refits=refits,
       weights=bind_rows(weights),eligibility=bind_rows(eligibility))
}
parts <- split(roster,paste(roster$early,roster$late,roster$held_sex))
stopifnot(length(parts)==8L)
results <- parallel::mclapply(parts,fit_assignment,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(names(parts)[bad]);stop(results[[bad[1]]])}
combined <- function(name) bind_rows(lapply(results,"[[",name))
quality <- combined("quality")
rows <- combined("rows")
omitted <- unlist(lapply(results,"[[","refits"),recursive=FALSE,use.names=FALSE)
stopifnot(length(omitted)==nrow(rows))
print(count(quality,study,status))
print(filter(rows,study=="common",group=="difference",early==1,late==1,held_sex=="F") %>%
      select(model,total_normal,total_adult_ctrl,total_adult,hmc_adult))
write_precise(rows,file.path(tables,"history_by_pool.tsv.gz"))
write_precise(quality,file.path(tables,"history_support.tsv"))
data.table::fwrite(combined("eligibility"),file.path(tables,"history_members.tsv.gz"),sep="\t")
saveRDS(combined("weights"),file.path(tables,"conditional_weights.rds"))
saveRDS(list(keys=rows[1:6],values=omitted),file.path(tables,"history_omissions.rds"))
cat(nrow(quality),"fits across eight assignments in",tables,"\n")
