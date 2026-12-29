# 34_regional/section_34t3_two_histone_models.R
# Which mark adds more information about the DNA response after RNA adjustment?
# Unit  one 25 kb bin in a population defined by H3K27me3 and switching
# Inputs  34t2 per-library ranks, 34n2 pilot DNA and 34r1 RNA design
# Outputs  34_regional/tables/joint_marks_{design.rds,models.tsv,
#          improvement.tsv,errors.tsv}
# Working directory  research/R. Rscript 34_regional/section_34t3_two_histone_models.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/joint_marks.R")
out <- "34_regional/tables"
d <- joint_inputs(out)$data
rna <- readRDS(file.path(out,"rna_adjust_design.rds"))$models$RNA_all
populations <- list(all = rep(TRUE,nrow(d)),marked = d$both,marked_AB = d$both & d$flip,other = !d$both)
common <- c(chromatin_terms,paste0(pc_change,"_sq"),rna)

# 34t3.1  Distinguish interactions with a level from two marks changing ---
# The rank shift is bounded when both groups have a high pooled rank.
# Include the two pooled levels and their squares first. Then compare
# the changes, their squares, and each interaction separately.
mark_models <- function(shift,level) {
    base <- c(common,ub_level,level,paste0(c(ub_level,level),"_sq"))
    joint <- c(base,ub_change,shift)
    additive <- c(joint,paste0(c(ub_change,shift),"_sq"))
    background <- c(additive, paired_terms(ub_level,c(level,shift)))
    list(U = c(base,ub_change), K = c(base,shift), both = joint, quadratic = additive,
         background = background, by_level = c(background,paired_terms(ub_change,level)),
         by_shift = c(background,paired_terms(ub_change,shift)),
         both_interactions = c(background,paired_terms(ub_change,c(level,shift))))
}
choices <- list(primary = mark_models(k36_change,k36_level),six = mark_models("k_all","k_all_level"))
models <- list()
comparisons <- list()
for (version in names(choices)) {
    specification <- choices[[version]]
    names(specification) <- paste(version,names(specification),sep = "_")
    models <- c(models,specification)
    comparisons[[version]] <- model_pairs(
        paste(version,c("U","K","both","quadratic","background","by_level","by_shift"),sep = "_"),
        paste(version,c("both","both","quadratic","background",rep("both_interactions",3L)),sep = "_"))
}
tests <- rbindlist(comparisons)
print(tests)

# 34t3.2  Predict each outcome on its own measurable support -------------
# The two main DNA endpoints are available in every eligible bin.
# Each pilot outcome has its own requirements. Retain those flags,
# including the observations omitted from one comparison but not another.
support <- as.data.table(lapply(d[, ..joint_outcomes],is.finite))
saveRDS(list(keys = d[, ..bed_keys], groups = populations, observed = support,
             predictors = models, tests = tests),file.path(out,"joint_marks_design.rds"))
scores <- gains <- errors <- list()
for (context in names(populations)) for (outcome in joint_outcomes) {
    keep <- populations[[context]] & support[[outcome]]
    target <- setNames(outcome,outcome)
    fit <- regional_accuracy(d[keep],target,models,tests,numerical_order = "release")
    name <- paste(context,outcome)
    scores[[name]] <- cbind(context = context,fit$metrics)
    gains[[name]] <- cbind(context = context,fit$changes)
    errors[[name]] <- cbind(context = context,fit$errors)
    cat(context,outcome,sum(keep),"bins\n")
}
changes <- rbindlist(gains)
print(changes[outcome == "adult_total_response" & context %in% c("all","marked_AB") &
              model2 %in% c("primary_both","six_both"), .(context,model1,model2,delta_q2,p025,p975)])
write_precise(rbindlist(scores),file.path(out,"joint_marks_models.tsv"))
write_precise(changes,file.path(out,"joint_marks_improvement.tsv"))
write_precise(rbindlist(errors),file.path(out,"joint_marks_errors.tsv"))
cat("Saved two-mark models, their increments and chromosome errors in",out,"\n")
