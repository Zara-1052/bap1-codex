# 84_spatial_recount/section_84i_adjust_activity.R
# How much of the U-associated flanking difference survives matching on activity?
# Unit: two differently responding groups in a date rotation and held DNA fold.
# Inputs: 81d DNA, 82a assignments and 84d–e sites and mark signals.
# Outputs: 84_spatial_recount/fits/pair_{inputs.tsv,weights.rds,balance.tsv.gz},
#          tables/residual_{fits.tsv,means.tsv,omissions.rds,range.tsv}
# Working directory: research/R
# Rscript 84_spatial_recount/section_84i_adjust_activity.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/paired_effects.R")
dir.create(fit_directory,showWarnings=FALSE)
data.table::setDTthreads(1L)
peaks <- read_support()
dna <- element_dna(peaks)
signal <- readRDS(file.path(audit_tables,"signal.rds"))
groups <- nomination_frames()
rotations <- read_rotations()
comparisons <- list(c("U","neither"),c("both","A"))
steps <- c("control","cal_Ac","cal_Ac_ATAC_K36")
fixed <- lapply(0:1,function(fold) baseline_features(peaks,dna,signal,fold))

# 1. This sensitivity analysis followed inspection of the four-group
# estimates. Adding measurements taken after deletion can condition on
# an intermediate effect and change the population represented.
r <- rotations[1, ]
x <- add_calibration(fixed[[1]],signal,r)
expanded <- activity_adjustment(x,signal,r,steps[3])
y <- evaluation_fields(dna,signal,r,0L)
example <- groups[[paste(r$split,"depth","group")]]
example <- filter(example,group %in% comparisons[[1]])
index <- example$row+1L
print(r)
print(head(data.frame(example,expanded[index,c("AcChange_mid","atacchange_mid","k36me2change_mid")],
                      held_ac=y[index,"mid_ac"],held_ub=y[index,"mid_ub"])))

# 2. Fit each comparison anew at each step. Two-group matching even
# on controls alone need not yield the same estimate as four-group
# matching. Save the group means for every feature at each step.
fit_pair <- function(i,pair,fold,step_id) {
  r <- rotations[i, ]
  arms <- comparisons[[pair]]
  step <- steps[step_id]
  labels <- groups[[paste(r$split,"depth","group")]]
  frame <- labels[labels$group %in% arms, ]
  x <- add_calibration(fixed[[fold+1L]],signal,r)
  design <- activity_adjustment(x,signal,r,step)[frame$row+1L, ]
  id <- (((i-1L)*2L+pair-1L)*2L+fold)*length(steps)+step_id-1L
  fit <- fit_record(design,frame,arms,id)
  y <- evaluation_fields(dna,signal,r,fold)
  eval <- evaluate_pair(fit,design,dna,peaks$chrom_number,y,fold,arms)
  code <- data.frame(contrast=paste(arms,collapse="_vs_"),step,rot=i-1L,fold)
  list(inputs=data.frame(fit$inputs,code),weights=fit$weights,
       estimates=data.frame(code,eval$estimates),profiles=data.frame(code,eval$profiles),
       balance=data.frame(fit=id,eval$balance))
}
demo <- fit_pair(1L,1L,0L,3L)
print(tail(demo$balance,10))
print(demo$estimates[c("mid_ub","mid_ac","mid_adult","mid_CAC")])

# 3. Inspect the two withheld chromatin changes and DNA outcomes
# separately. ATAC and H3K36me2 now enter the fit by construction.
all_fits <- list()
for (i in seq_len(nrow(rotations))) {
  for (pair in seq_along(comparisons)) for (fold in 0:1) for (step_id in seq_along(steps)) {
    all_fits[[length(all_fits)+1L]] <- fit_pair(i,pair,fold,step_id)
  }
  cat("Completed paired fits at rotation",i-1L,"\n")
}
inputs <- bind_rows(lapply(all_fits,"[[","inputs"))
weights <- bind_rows(lapply(all_fits,"[[","weights"))
balance <- bind_rows(lapply(all_fits,"[[","balance"))
summaries <- bind_rows(lapply(all_fits,"[[","estimates"))
profiles <- bind_rows(lapply(all_fits,"[[","profiles"))
stopifnot(all(inputs$fit==seq_len(nrow(inputs))-1L))
average <- summaries %>% group_by(contrast,step) %>% summarise(across(where(is.numeric),mean),.groups="drop")
print(as.data.frame(select(average,contrast,step,mid_ub,mid_ac,mid_atac,mid_k36me2,mid_adult,mid_CAC)))
tracked <- c("min_ess","largest","max_gap","mid_adult","mid_CAC","mid_ub","mid_ac","outer_ac")
ranges <- summaries %>% group_by(rot,contrast,step) %>% summarise(across(all_of(tracked),mean),.groups="drop") %>%
  group_by(contrast,step) %>% summarise(across(all_of(tracked),list(low=min,high=max)),.groups="drop")
print(select(ranges,contrast,step,mid_ac_low,mid_ac_high,mid_ub_low,mid_ub_high))

write_precise(inputs,file.path(fit_directory,"pair_inputs.tsv"))
saveRDS(weights,file.path(fit_directory,"pair_weights.rds"))
write_precise(balance,file.path(fit_directory,"pair_balance.tsv.gz"))
write_precise(summaries,file.path(audit_tables,"residual_fits.tsv"))
write_precise(average,file.path(audit_tables,"residual_means.tsv"))
write_precise(ranges,file.path(audit_tables,"residual_range.tsv"))
saveRDS(profiles,file.path(audit_tables,"residual_omissions.rds"))
cat(nrow(weights),"weights and",nrow(profiles),"held profiles in",audit_root,"\n")
