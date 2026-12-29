# 53_sequence/section_53q_control_error.R
# Do sequence scores predict change beyond the reproducible part of control DNA?
# Unit: slope or out-of-chromosome improvement for one response and adjustment.
# Inputs: 53p per-chromosome cross-products and cell support.
# Outputs: 53_sequence/tables/cross_{effects,fit,prediction,differences}_{3,8}*.tsv*
# Working directory: research/R
# Rscript 53_sequence/section_53q_control_error.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/crossed_models.R")
tables <- "53_sequence/tables"
depths <- c(3L,8L)
data.table::setDTthreads(1L)

# 1. Follow the measured control-adjusted covariance in normally
# gaining windows. Scores in this example adjust linearly for total
# modified DNA in P12 and adult controls, measured in the opposite sex.
first <- readRDS(file.path(tables,"moments_3.rds"))
gains <- aggregate_cross(first,"gain")
print(gains$observations)
terms <- c(sequence_terms,adjustments$linear)
fit <- fit_cross(gains$covariance[["11"]],terms)
print(fit$condition)
print(fit$slopes[[1]][,"total_adult"])

# 2. Fit all proposed adjustments at two depth cutoffs. Covariance
# instability can preclude prediction even when the full estimate exists.
# Keep the repeated full-gene selection in distinct output tables.
for (depth in depths) for (end in c("","_full_end")) {
  values <- readRDS(file.path(tables,paste0("moments_",depth,end,".rds")))
  examples <- contrast_groups
  if (end!="") {
    values$support$group <- sub("_restored$","",values$support$group)
    examples <- filter(examples,group=="P20_high")
  }
  results <- analyze_cross(values,depth,examples)
  print(table(results$fit$error))
  print(results$prediction %>% filter(adjustment=="linear",outcome=="total_adult") %>%
           select(group,tiles_min,baseline,residual,sequence_improvement))
  for (name in names(results)) {
    ext <- if (name %in% c("effects","differences")) ".tsv.gz" else ".tsv"
    path <- file.path(tables,paste0("cross_",name,"_",depth,end,ext))
    write_precise(results[[name]],path)
    cat(nrow(results[[name]]),"rows in",path,"\n")
  }
}
