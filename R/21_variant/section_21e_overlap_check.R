# 21_variant/section_21e_overlap_check.R
# Can a lower ridge penalty restore overlap at 12.5–50 kb?
# Unit: an oriented pair of lineage arms, split by the H2AK119ub change.
# Inputs: 21c measurements under the historical replicate-number split.
# Output: tables/historical/overlap_diagnostic.tsv.
# Working directory: research/R
# Rscript 21_variant/section_21e_overlap_check.R

library(data.table)
setDTthreads(1L)
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/arm_balance.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
output <- "21_variant/tables/historical/overlap_diagnostic.tsv"
data <- read_effects(arm_dir,"lineage",5L,historical=TRUE)

# 21e.i  Reproduce the early diagnostic before the split correction ----
# This was an exploratory check on estimability. Keep failed and singular
# fits visible. No weighted DNA estimate is produced from this sweep.
diagnostic <- list()
for (part in c("A","B")) {
  score <- data[[paste0("ub_",part)]]
  select <- abs(score) >= quantile(abs(score), .8)
  chosen <- data[select]
  score <- score[select]
  for (model in c("baseline","baseline_DNA","other_marks")) {
    batch <- if (model == "baseline") NULL else "A"
    concurrent <- if (model == "other_marks") setdiff(balance_marks,"ub") else character()
    terms <- balance_features(chosen,other_half[[part]],batch,concurrent)
    for (alpha in c(.005,.00005,0)) {
      result <- overlap_weights(score,terms,alpha,tol=1e-10)
      fit <- result$fit
      key <- paste(part,model,alpha)
      diagnostic[[key]] <- data.table(chip_split=part, model=model, other=length(concurrent),
                                      penalty=alpha, ESS=result$ess, max_weight=max(result$w),
                                      errors=mean((fit$probability >= .5) != (score > 0)),
                                      intercept=result$intercept, residual=result$imbalance,
                                      worst=result$balance$feature[which.max(abs(result$balance$weighted))],
                                      newton_iterations=fit$iterations, fallback=fit$fallback,
                                      fallback_gradients=if (fit$fallback) fit$gradient_evaluations else NA_integer_,
                                      fallback_step=if (fit$fallback) fit$fallback_step else NA_integer_,
                                      converged=fit$converged,
                                      supported=result$supported)
    }
  }
}
sweep <- rbindlist(diagnostic)
print(sweep)
fwrite(sweep,output,sep="\t")
cat("Saved",output,"\n")
