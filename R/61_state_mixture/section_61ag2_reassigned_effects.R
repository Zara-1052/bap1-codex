# 61_state_mixture/section_61ag2_reassigned_effects.R
# Does the age contrast weaken more after true pseudotime matching than after reassigning weights?
# Unit    One reselected and rebalanced age comparison for one complete reassignment.
# Inputs  61ag reassigned profiles, 61ad baseline, 61ae actual fits and 61b counts.
# Outputs 61_state_mixture/tables/reassigned_tests.tsv.gz, reassigned_summary.tsv and marker weights.
# From research/R in mariner_env run   Rscript 61_state_mixture/section_61ag2_reassigned_effects.R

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
anchor <- elements$clear & elements$away
reference <- readRDS(file.path(out,"reassigned_profiles.rds"))
fixed <- read.delim(file.path(out,"cell_reselection.tsv"))
actual <- subset(fixed,bulk_test=="all")
baseline <- lapply(normal_cell_profiles(out,elements),function(x) x[anchor,state_names])
technical <- sequence_covariates(elements)[anchor,]
raw <- bulk_counts()[anchor,]
early <- c("P04diff","P07diff")
late <- "P14diff"
n <- ncol(reference[[1]])-1L
data.table::setDTthreads(1L)

# 1. Replace only the differentiating profiles. Row indices below refer
# to the distant subset. Save the original autosomal IDs with each fit.
trial_profiles <- function(sex,rule,trial) {
  d <- baseline[[sex]]
  for (state in c(early,late)) d[,state] <- reference[[paste(sex,state,rule,sep="/")]][,trial+1L]
  d
}

# 2. The actual weighting is trial zero. Repeat selection, balancing and
# held-out profile evaluation under each shuffled assignment.
results <- summaries <- weights <- list()
for (train in c("F","M")) for (method in c("time","time_depth")) {
  test <- unname(held_out[train])
  observed <- actual[actual$train==train & actual$mode==method,]
  stopifnot(nrow(observed)==1L)
  ratios <- matrix(NA_real_,n+1L,12L,dimnames=list(NULL,bulk_names))
  separation <- numeric(n+1L)
  for (trial in 0:n) {
    p <- trial_profiles(train,method,trial)
    q <- trial_profiles(test,method,trial)
    score <- (rowMeans(p[,early])+.25)/(p[,late]+.25)
    sets <- age_tails(seq_len(nrow(p)),score)
    i <- sets$i
    j <- sets$j
    fit <- direct_weights(p,technical,NULL,i,j,early,late)
    ref <- direct_profile(q,i,j,fit$wa,fit$wb,early,late)$summary
    ratio <- log2(weighted_signal(fit$wa,raw[i,])/weighted_signal(fit$wb,raw[j,]))
    estimates <- library_effect(ratio,exact=FALSE)
    ratios[trial+1L,] <- ratio
    separation[trial+1L] <- ref$direct
    if (trial==0L) stopifnot(abs(observed$effect-estimates$effect)<1e-7,
                              abs(observed$heldout_direct-ref$direct)<1e-7)
    key <- paste(train,method,trial,sep="/")
    results[[key]] <- data.frame(train=train,test=test,rule=method,trial=trial,ref,fit$support,
                                 estimates,t(setNames(ratio,bulk_names)))
    weights[[key]] <- list(i=which(anchor)[i]-1L,j=which(anchor)[j]-1L,wi=fit$wa,wj=fit$wb)
    if (trial%%20L==0L) cat(train,method,trial,"of",n,"adult effect",estimates$effect,"\n")
  }

  # 3. A comparison with simulated support does not increase the number
  # of animals. The last contrast uses one observation per laboratory library.
  effects <- library_effect(ratios,exact=FALSE)$effect
  difference <- library_effect(ratios[1,]-colMeans(ratios[-1,]))
  summaries[[length(summaries)+1L]] <- data.frame(train=train,test=test,rule=method,n=n,
    actual=effects[1],avg=mean(effects[-1]),p025=unname(quantile(effects[-1],.025)),
    p975=unname(quantile(effects[-1],.975)),below=sum(effects[-1]<=effects[1]),
    direct=separation[1],avg_direct=mean(separation[-1]),below_direct=sum(separation[-1]<=separation[1]),
    difference)
}
summary <- do.call(rbind,summaries)
print(summary[c("train","rule","actual","avg","below","direct","avg_direct","below_direct")])
write_precise(do.call(rbind,results),file.path(out,"reassigned_tests.tsv.gz"))
write_precise(summary,file.path(out,"reassigned_summary.tsv"))
saveRDS(weights,file.path(out,"reassigned_marker_weights.rds"))
cat("Saved",length(results),"matched effects to",out,"\n")
