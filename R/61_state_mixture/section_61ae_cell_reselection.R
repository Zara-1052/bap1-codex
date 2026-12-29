# 61_state_mixture/section_61ae_cell_reselection.R
# Does the differentiating-age contrast survive matching normal nuclei on depth and pseudotime?
# Unit    One panel selected and reweighted under an explicit per-nucleus rule.
# Inputs  61ad profiles, 61y age panels, 61a elements and 61b bulk insertions.
# Outputs 61_state_mixture/tables/cell_transfer.tsv, cell_reselection* and all site weights.
# From research/R in mariner_env run   Rscript 61_state_mixture/section_61ae_cell_reselection.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
source("61_state_mixture/age_markers.R")
source("61_state_mixture/direct_age.R")
source("61_state_mixture/cell_profiles.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
profiles <- normal_cell_profiles(out,elements)
direct <- read.delim(file.path(out,"age_direct.tsv.gz"))
original <- readRDS(file.path(out,"age_direct_weights.rds"))
raw <- bulk_counts()
technical <- sequence_covariates(elements)
anchor <- elements$clear & elements$away
controls <- control_means(relative_signal(raw,anchor))
early <- c("P04diff","P07diff")
late <- "P14diff"
rules <- c("equal","time","coarse","depth","time_depth")
data.table::setDTthreads(1L)

# 1. Keep every other normal class fixed. Only the three differentiating
# profiles receive alternative within-library weights.
replace_differentiating <- function(normal,rule) {
  result <- normal[,state_names]
  if (rule!="equal") {
    for (state in c(early,late)) result[,state] <- normal[,paste0(state,"Q",rule)]
  }
  result
}
fixed <- subset(direct,group=="P04P07diff" & region=="main" & rule=="main" &
                 assay=="end" & bulk_test=="all")
print(fixed[c("fit_id","train","test_direct","effect")])

# 2. Evaluate the same 61y markers first. Reselecting the sites separately
# then asks how the marker definition itself changes under the new weights.
transfer <- scores <- chosen <- libraries <- weights <- list()
for (train in c("F","M")) {
  test <- unname(held_out[train])
  old <- fixed$fit_id[fixed$train==train]
  previous <- original[[old]]
  for (rule in rules) {
    reference <- replace_differentiating(profiles[[train]],rule)
    external <- replace_differentiating(profiles[[test]],rule)
    comparison <- direct_profile(external,previous$i+1L,previous$j+1L,previous$wi,previous$wj,early,late)
    transfer[[length(transfer)+1L]] <- data.frame(train=train,test=test,mode=rule,original=old,comparison$summary)
    score <- (profile_mean(reference,early)+.25)/(reference[,late]+.25)
    tails <- age_tails(which(anchor),score)
    i <- tails$i
    j <- tails$j
    study <- if (rule %in% c("equal","time","time_depth")) age_training else age_training[1,]

    # 3. Check the selected profile, opposite series and its equal-cell
    # alternative before evaluating the adult bulk observations.
    for (k in seq_len(nrow(study))) {
      prior <- study$old[k]
      held <- study$test[k]
      fit <- direct_weights(reference,technical,controls[[prior]],i,j,early,late)
      id <- paste0("nucleus_",length(weights)+1L)
      meta <- data.frame(fit_id=id,train=train,test=test,mode=rule,old=prior,bulk_test=held,
                         n=length(i),fit$support)
      checks <- list(chosen=reference,heldout=external,allcells=profiles[[test]][,state_names])
      for (role in names(checks)) {
        result <- direct_profile(checks[[role]],i,j,fit$wa,fit$wb,early,late)
        for (field in names(result$summary)) meta[[paste(role,field,sep="_")]] <- result$summary[[field]]
        chosen[[length(chosen)+1L]] <- data.frame(result$signal,fit_id=id,role=role)
      }
      response <- weighted_atac(elements,raw,i,j,fit$wa,fit$wb,held)
      estimates <- data.frame(meta,response$summary)
      for (state in c(early,late)) {
        compare <- profiles[[test]][,paste0(state,c("Qlow","Qhigh"))]
        ratio <- log2(weighted_signal(fit$wa,compare[i,])/weighted_signal(fit$wb,compare[j,]))
        estimates[[paste0(state,"_low_minus_high")]] <- ratio[1]-ratio[2]
      }
      scores[[id]] <- estimates
      libraries[[id]] <- data.frame(fit_id=id,t(setNames(log2(response$a/response$b),bulk_names)))
      weights[[id]] <- list(i=i-1L,j=j-1L,wi=fit$wa,wj=fit$wb)
      cat(id,train,rule,held,"normal separation",meta$heldout_direct,"adult ratio",estimates$effect,"\n")
    }
  }
}
scores <- as.data.frame(data.table::rbindlist(scores,fill=TRUE,use.names=TRUE))
write_precise(do.call(rbind,transfer),file.path(out,"cell_transfer.tsv"))
write_precise(scores,file.path(out,"cell_reselection.tsv"))
write_precise(do.call(rbind,chosen),file.path(out,"cell_reselection_profiles.tsv.gz"))
write_precise(do.call(rbind,libraries),file.path(out,"cell_reselection_libraries.tsv"))
saveRDS(weights,file.path(out,"cell_reselection_weights.rds"))
cat(nrow(scores),"age marker reselections saved to",out,"\n")
