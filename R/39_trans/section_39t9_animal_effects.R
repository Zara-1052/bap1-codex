# 39_trans/section_39t9_animal_effects.R
# Does the per-animal marker ratio distinguish mutant from control?
# Unit  one unpaired three-versus-three genotype comparison of contact ratios
# Inputs  39t8 separate library scores for adult 25 kb and both ages at 100 kb
# Outputs  39_trans/tables/saddle/{animal_scores.tsv,animal_effects.tsv}
# Working directory  research/R. Rscript 39_trans/section_39t9_animal_effects.R

source("39_trans/saddle_inputs.R")
paths <- list.files(file.path(folder,"animals"),"[.]rds$",full.names=TRUE)
inputs <- lapply(paths,readRDS)
stopifnot(length(paths)==18L)
scores <- rbindlist(lapply(inputs,"[[","scores"))
keys <- c("timepoint","res_kb","corner_pct","partition","regime","mark")
setorderv(scores,c(keys,"library"))
stopifnot(!anyDuplicated(scores,by=c(keys,"library")),all(scores[, .N,by=keys]$N==6L))
print(scores[timepoint=="adult" & partition=="fixedctrl" & mark=="K119ub" & regime=="trans"])
write_precise(scores,file.path(folder,"animal_scores.tsv"))

# 39t9.1  Use the published equal-variance test on the log scale ---------
# The reported log2 fold change is instead the logarithm of the ratio
# of two arithmetic means. Save both estimands. Six animals define the
# uncertainty in this comparison. Genomic omissions answer another question.
estimate <- function(values,groups) {
    wt <- values[groups=="ctrl"]
    ko <- values[groups=="mut"]
    test <- t.test(log2(ko),log2(wt),var.equal=TRUE)
    data.table(WT_1=wt[1],WT_2=wt[2],WT_3=wt[3],KO_1=ko[1],KO_2=ko[2],KO_3=ko[3],
          WT_mean=mean(wt),KO_mean=mean(ko),log2_KO_over_WT=log2(mean(ko)/mean(wt)),
          difference_of_logs=mean(log2(ko))-mean(log2(wt)),
          t=unname(test$statistic),p=test$p.value,df=unname(test$parameter),
          lower=test$conf.int[1],upper=test$conf.int[2],
          clean_sep=min(ko)>max(wt) | max(ko)<min(wt))
}
results <- scores[,estimate(score,group),by=keys]
print(results[partition=="fixedctrl",.(timepoint,res_kb,mark,regime,log2_KO_over_WT,t,p)])
write_precise(results,file.path(folder,"animal_effects.tsv"))
cat("Saved animal-level scores and genotype tests in",folder,"\n")
