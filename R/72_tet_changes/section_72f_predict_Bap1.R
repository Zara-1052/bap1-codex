# 72_tet_changes/section_72f_predict_Bap1.R
# Does knowing the Tet knockout change improve prediction of a Bap1 change?
# Unit: one gene on a chromosome left out of model fitting.
# Inputs: 72d memberships and normal and mutant measurements on two dyad halves.
# Outputs: 72_tet_changes/tables/gene_predictions.tsv, prediction_sets.tsv.gz,
# 72_tet_changes/prediction/{features,predictions,coefficients}.rds
# Working directory: research/R
# Rscript 72_tet_changes/section_72f_predict_Bap1.R

suppressPackageStartupMessages(library(dplyr))
source("72_tet_changes/gene_groups.R")
source("72_tet_changes/held_chromosome.R")
source("shared/precision.R")
out <- "72_tet_changes/prediction"
dir.create(out,showWarnings=FALSE)
genes <- gene_panel()
groups <- selected_genes()$primary
values <- gene_states()
penalty <- 20
minimum <- 20L
state_fields <- c("wt_m","wt_h","p7_m","p7_h","aC_m","aC_h","eC_m","eC_h")
models <- c("long","long_both","shared_active")
data.table::setDTthreads(1L)

# 1. A split is usable only if both halves have 20 dyads, both
# RNA references are observed, and all gene outcomes are defined.
# The four normal methylation profiles come from the opposite fold.
make_features <- function(group,k) {
  test <- values[[paste0("test_",k)]]
  training <- values[[paste0("test_",1L-k)]]
  accepted <- groups[[group]] & genes$both_assayed & training$n>=minimum & test$n>=minimum &
              complete.cases(training) & complete.cases(test)
  selection <- data.frame(group,test_fold=k,id=genes$id,member=groups[[group]],
      RNA=genes$both_assayed,train_n=training$n,test_n=test$n,
      train_complete=complete.cases(training),test_complete=complete.cases(test),accepted)
  g <- genes[accepted, ]
  basic <- data.frame(size=log(g$length),density=log(g$n/g$length),pc=log1p(g$pc56),gc=log1p(g$gc56))
  state <- data.frame(basic,training[accepted,state_fields])
  list(selection=selection,id=g$id,chrom=g$chrom,expression=basic,state=state,test=test[accepted, ])
}
example <- make_features("long_both",0L)
print(table(example$chrom))
print(head(data.frame(gene=genes$name[example$id+1L],example$state)))

# 2. Inspect a held chromosome in the normal-state model. The
# other chromosomes set the feature means and population standard
# deviations before any interaction or square terms are made.
train <- example$chrom!="chr1"
normal <- ridge_fold(example$state,example$test$baKO_h,train,degree=1L,penalty)
print(data.frame(mean=normal$center,scale=normal$scale,coefficient=normal$beta[,1]))
print(head(data.frame(gene=genes$name[example$id[!train]+1L],
          observed=example$test$baKO_h[!train],predicted=normal$prediction[,1])))

# 3. A negative addition to Q² means worse prediction. The
# denominator is the total sum of squares about the observed mean
# in this evaluation population. It is held fixed across recipes.
score_prediction <- function(x) {
  baseline <- sum((x$ba_pred-x$baKO)^2)
  extended <- sum((x$ba_extended-x$baKO)^2)
  total <- sum((x$baKO-mean(x$baKO))^2)
  stopifnot(total>0)
  data.frame(rho=cor(x$pcKO,x$baKO,method="spearman"),
      resid_rho=cor(x$pcKO-x$pc_pred,x$baKO-x$ba_pred,method="spearman"),
      q2=1-baseline/total,added_q2=(baseline-extended)/total)
}

# 4. Rotate the test dyad half and response while retaining each
# prediction and training chromosome set. Both halves share genes.
# Two rotations do not create independent biological replicates.
features <- membership <- predictions <- coefficients <- results <- list()
for (k in 0:1) for (group in models) {
  f <- make_features(group,k)
  panel <- paste(group,k)
  membership[[panel]] <- f$selection
  features[[panel]] <- f[c("id","chrom","expression","state")]
  for (mark in c("m","h","s","r")) {
    pc <- f$test[[paste0("pcKO_",mark)]]
    lab <- f$test[[paste0("baKO_",mark)]]
    for (recipe in c("expression","state")) for (degree in 1:2) {
      fit <- hold_out_chromosomes(f[[recipe]],pc,lab,f$chrom,degree,penalty)
      name <- paste(group,k,mark,recipe,degree)
      predictions[[name]] <- data.frame(id=f$id,chrom=f$chrom,fit$estimates)
      coefficients[[name]] <- fit$models
      results[[name]] <- data.frame(group,n=length(pc),test_fold=k,recipe,degree,mark,
                      score_prediction(fit$estimates))
    }
  }
  cat("Held dyad half",k,group,length(f$id),"genes\n")
}
summary <- bind_rows(results)
print(filter(summary,group=="long_both",mark %in% c("h","r"),recipe=="state"))
saveRDS(features,file.path(out,"features.rds"))
saveRDS(predictions,file.path(out,"predictions.rds"))
saveRDS(coefficients,file.path(out,"coefficients.rds"))
write_precise(bind_rows(membership),file.path(tet_tables,"prediction_sets.tsv.gz"))
write_precise(summary,file.path(tet_tables,"gene_predictions.tsv"))
cat(nrow(summary),"evaluations and fitted models saved in",out,"and",tet_tables,"\n")
