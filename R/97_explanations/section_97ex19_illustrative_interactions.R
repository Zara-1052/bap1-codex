# 97_explanations/section_97ex19_illustrative_interactions.R
# What follows from four hypothetical group means?
# Unit    An invented percentage in the discussion, with no replicates.
# Inputs  DNTM3A1-experiment.md lines 50–84, 117–132 and 221–235.
# Outputs 97_explanations/tables/example_{interactions,coefficients}.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex19_illustrative_interactions.R

source("shared/precision.R")
out <- "97_explanations/tables"
examples <- data.frame(context=c("CG","CAC"),WT=c(40,3),Bap1=c(55,4.5),
                       Dnmt3a=c(20,.1),both=c(20,.1))
cat("Teaching arithmetic only. No corresponding four-group observations.\n")

# 1. Compare the Bap1 effect in two backgrounds. Each input row is
# complete as an arithmetic example but supplies no variance estimate.
examples$reference_points <- examples$Bap1-examples$WT
examples$residual_points <- examples$both-examples$Dnmt3a
examples$interaction_points <- examples$residual_points-examples$reference_points
print(examples)
write_precise(examples,file.path(out,"example_interactions.tsv"))

# 2. Preserve the analogous symbolic contrast in the next table of
# the source. It supplies labels only. Do not impute other observations
# from the hypothetical percentages or the single-gene deletion study.
weights <- data.frame(Bap1_loss=c(FALSE,TRUE,FALSE,TRUE),
    other_background=c(FALSE,FALSE,TRUE,TRUE),reference=c(-1,1,0,0),residual=c(0,0,-1,1))
weights$interaction <- weights$residual-weights$reference
weights$example_column <- c("WT","Bap1","Dnmt3a","both")
weights$symbolic_column <- c("WT,WT","BKO,WT","WT,Ubmut","BKO,Ubmut")
weights$observed_occupancy <- NA_real_
weights$observed_modification <- NA_real_
values <- as.matrix(examples[weights$example_column])
stopifnot(all(drop(values%*%weights$interaction)==examples$interaction_points))
print(weights)
write_precise(weights,file.path(out,"example_coefficients.tsv"))
cat("No standard error or significance can be computed from these four means alone.\n")
