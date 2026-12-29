# 68_rank/section_68nr04_residual_estimates.R
# What does the rank test imply when the two mice are combined?
# Unit: a matched determinant or normalized residual by measurement base and score class.
# Inputs: full and deleted estimates from 68nr03.
# Outputs: tables/rank_check.tsv, rank_assignments.tsv and reference_strength.tsv.
# Working directory: research/R
# Rscript 68_rank/section_68nr04_residual_estimates.R

suppressPackageStartupMessages(library(dplyr))
source("68_rank/affine_restriction.R")
data <- data.table::fread(file.path(rank_tables,"rank_omissions.tsv.gz"),data.table=FALSE,
                          colClasses=c(split="character"))
metrics <- c("measured_gap","weighted_gap","residual","numerator","denominator",
             "positive_fraction","signed_fraction")

# 1. A ratio can be large because the denominator is small.
# Check the signed reference determinant and positive fraction
# before normalizing. The null prediction concerns the numerator.
strength <- data %>% group_by(threshold,group,base) %>% summarise(
    smallest_den=min(denominator),largest_den=max(denominator),
    smallest_signed=min(signed_fraction),smallest_positive=min(positive_fraction),.groups="drop")
stopifnot(min(strength$smallest_den)>0)
write_precise(strength,file.path(rank_tables,"reference_strength.tsv"))
write_precise(filter(data,omit==0),file.path(rank_tables,"rank_assignments.tsv"))

# 2. Average the per-mouse ratios in each split. The measured and
# determinant-weighted gaps are distinct diagnostic quantities.
arms <- split(data,interaction(data[c("threshold","group","base")],drop=TRUE))
results <- lapply(arms,function(x) {
  mice <- list()
  for (sample in mouse_ids) {
    screens <- list()
    for (key in age_screens) {
      y <- x[x$sample==sample & x$split==key,]
      stopifnot(nrow(y)==20,!anyDuplicated(y$omit))
      screens[[key]] <- as.matrix(y[match(0:19,y$omit),metrics])
    }
    mice[[sample]] <- screens
  }
  mice$mice <- Map(function(a,b) (a+b)/2,mice$CBM2,mice$CBM3)
  bind_rows(lapply(names(mice),function(sample) {
     summary <- summarize_screens(mice[[sample]])
     data.frame(sample,threshold=x$threshold[1],group=x$group[1],base=x$base[1],metric=metrics,summary)
  }))
})
report <- bind_rows(results)
print(filter(report,sample=="mice",threshold==5,group=="both",base=="reported"))
print(filter(report,sample=="mice",metric=="residual",base=="reported"))
write_precise(report,file.path(rank_tables,"rank_check.tsv"))
cat("Saved",nrow(report),"rank estimates and genomic intervals in",rank_tables,"\n")
