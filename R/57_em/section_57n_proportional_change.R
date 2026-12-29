# 57_em/section_57n_proportional_change.R
# Is the larger absolute decline at normal gains a larger fractional decline?
# Unit: one cross-sex profile or slope on CpGs in a held-out chromosome.
# Inputs: 57l chromosome cross-products at common depth three, 57i and 57m estimates.
# Outputs: 57_em/tables/ratios.tsv, scales.tsv, training_scales.rds, scale_predictions.rds.
# Working directory: research/R
# Rscript 57_em/section_57n_proportional_change.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/profile_scale.R")
blocks <- readRDS(file.path(em_tables,"projection_blocks.rds"))
groups <- moment_groups
comparisons <- em_comparisons[1:5]

# 1. Predict chr1 using the other eighteen autosomes in the general
# probability sample. A coefficient ratio scales the sequence slope.
# A profile projection fits every measured strand gap simultaneously.
example <- blocks[["11"]]
trained <- train_scale(example$background)
print(c(profile=trained$profile["full","chr1"],slope=trained$A["full","chr1"]))
gain <- apply_scale(example$gain,trained)
print(gain["full",c("control_A","mutant_A","A_ratio","profile_projection",
                    "other_profile_prediction_A","other_profile_remainder_A")])

# 2. Estimate a separate background scale for each assignment. In the
# same chromosome comparison all groups use the same external scale.
# Preserve negative residual products. Do not truncate fractions at one.
training <- lapply(blocks,function(x) train_scale(x$background))
predictions <- setNames(lapply(groups,function(group) {
  estimates <- lapply(age_screens,function(label) apply_scale(blocks[[label]][[group]],training[[label]]))
  valid <- Reduce(intersect,lapply(estimates,colnames))
  setNames(lapply(estimates,function(m) m[,valid,drop=FALSE]),age_screens)
}),groups)
saveRDS(training,file.path(em_tables,"training_scales.rds"))
saveRDS(predictions,file.path(em_tables,"scale_predictions.rds"))

# 3. Distinguish averaging four ratios from dividing two means. Match
# the alternative groups on the same assignment before differencing.
pooled <- lapply(predictions,function(x) ratio_after_pooling(Reduce("+",x)/4))
difference <- function(a,b) {
  fields <- intersect(colnames(a),colnames(b))
  a[,fields,drop=FALSE]-b[,fields,drop=FALSE]
}
for (choice in comparisons) {
  key <- paste(choice,collapse="_minus_")
  a <- choice[1]
  b <- choice[2]
  predictions[[key]] <- Map(difference,predictions[[a]],predictions[[b]])
  pooled[[key]] <- difference(pooled[[a]],pooled[[b]])
}
scales <- bind_rows(lapply(names(predictions),function(group) {
  m <- predictions[[group]]
  result <- genomic_interval(Reduce("+",m)/4)
  # Test batch 1 is selected by adult batch 2. This reuses each
  # measured pair twice, once for each P12 suffix.
  result$batch1 <- (m[["12"]][1,]+m[["22"]][1,])/2
  result$batch2 <- (m[["11"]][1,]+m[["21"]][1,])/2
  data.frame(group,result) %>% rename(stat=measure,estimate=value)
}))
ratios <- bind_rows(lapply(names(pooled),function(group)
    data.frame(group,genomic_interval(pooled[[group]])) %>% rename(stat=measure)))
print(subset(ratios,stat=="A_ratio"))
print(subset(scales,group=="gain" & stat %in% c("A_ratio","within_fraction","other_profile_fraction")))

# 4. Confirm that reusing products gives the measured slopes and
# moments from the common sites, before any ratios are taken.
before <- read.delim(file.path(em_tables,"side_slopes.tsv.gz")) %>%
   filter(rule=="all3",measure=="A",group %in% groups) %>%
   transmute(group,stat=c(ctrl="control_A",mut="mutant_A",difference="change_A")[method],value=estimate)
moments <- read.delim(file.path(em_tables,"shared.tsv.gz")) %>%
   filter(coverage=="primary",response=="T_minus",component=="raw",measure %in% c("C","M","shared","delta")) %>%
   transmute(group,stat=c(C="C",M="M",shared="cross",delta="observed_change2")[measure],value)
check <- left_join(bind_rows(before,moments),scales,by=c("group","stat"),relationship="one-to-one")
stopifnot(nrow(check)==7L*length(groups),max(abs(check$estimate-check$value))<1e-8)
write_precise(scales,file.path(em_tables,"scales.tsv"))
write_precise(ratios,file.path(em_tables,"ratios.tsv"))
cat(nrow(ratios),"pooled ratios and",nrow(scales),"estimates averaged after fitting in",em_tables,"\n")
