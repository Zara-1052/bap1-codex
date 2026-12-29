# 21_variant/section_21e2_first_failure.R
# Why did the first arm-balancing analysis stop before reporting its estimates?
# Historical calculation. Use 21e for the complete supported comparison.
# Unit: one balancing model within a distance, mark and numbered split.
# Inputs: 21e weights, feature checks and effects under tables/historical.
# Outputs: tables/historical/first_attempt with the first failed balance
# requirement, all earlier decisions and the change in retained comparisons.
# Working directory: research/R
# Rscript 21_variant/section_21e2_first_failure.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
archive <- "21_variant/tables/historical"
out <- file.path(archive,"first_attempt")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
features <- fread(file.path(archive,"balance_checks.tsv.gz"))
effects <- fread(file.path(archive,"balanced.tsv"))
bands <- 0:5
selectors <- c("atac","ac","ub","z")
splits <- c("A","B")
designs <- data.table(model=c("baseline","baseline_DNA","other_marks","baseline_DNA","other_marks"),
                      dna_test=c("both","B","B","A","A"))
keys <- c("band","selector","chip_split","model","dna_test")

# 21e2.1  Look first at the 12.5–50 kb H2AK119ub model ----
# A large orientation imbalance would leave the chosen side recognizable
# from its initial state. An apparently balanced fit may also put nearly
# all weight on a few sites. Inspect these two failures separately.
wide <- readRDS(file.path(archive,"weights/5_ub_A.rds"))
w <- wide$other_marks_B
residual <- features[band==5L & selector=="ub" & chip_split=="A" &
                     model=="other_marks" & dna_test=="B"]
print(head(residual[order(-abs(weighted)),.(feature,unweighted,weighted)]))
cat("Selected",nrow(wide),"pairs, effective size",1/sum(w^2),
    "largest residual",max(abs(residual$weighted)),"\n")

# 21e2.2  Apply the original assertion in its execution order ----
# The first program required finite weights, orientation mean near zero
# and every standardized residual below 0.005 in magnitude. A failed
# model stopped the entire program. Only complete panels were printed.
diagnostics <- features[,.(worst=feature[which.max(abs(weighted))],
                          imbalance=max(abs(weighted))),by=keys]
inspect_panel <- function(b,mark,split) {
  file <- paste0(b,"_",mark,"_",split,".rds")
  rows <- readRDS(file.path(archive,"weights",file))
  stopifnot(!anyDuplicated(rows$id),all(rows$orientation %in% c(-1,1)))
  tests <- copy(designs)
  tests[,fit:=.I]
  tests[,column:=paste(model,dna_test,sep="_")]
  measurements <- rbindlist(lapply(tests$column,function(name) {
    weight <- rows[[name]]
    stopifnot(length(weight)==nrow(rows))
    data.table(column=name,finite=all(is.finite(weight)),min_weight=min(weight),
      weight_sum=sum(weight),intercept=abs(sum(rows$orientation*weight)),
      n_selected=nrow(rows),ESS=1/sum(weight^2))
  }))
  checks <- merge(tests,measurements,by="column",sort=FALSE)
  checks[,c("band","selector","chip_split"):=list(b,mark,split)]
  merge(checks,diagnostics,by=keys,sort=FALSE)[order(fit)]
}
panels <- list()
for (b in bands) {
  for (mark in selectors) {
    for (split in splits) {
      i <- length(panels)+1L
      panels[[i]] <- cbind(panel=i,inspect_panel(b,mark,split))
    }
  }
}
tests <- rbindlist(panels)
tests[,step:=.I]
tests[,first_rule:=finite & intercept<.0001 & imbalance<.005]
bad <- tests[first_rule==FALSE][1]
print(bad)
if (is.na(bad$step)) stop("Expected the historical balance assertion to fail")
tests[,attempted:=step<=bad$step]
tests[,printed:=panel<bad$panel]
tests[,stage:=fcase(printed,"completed panel",step<bad$step,"passed before termination",
                    step==bad$step,"first failure",default="not reached")]

# 21e2.3  What could the later rule report? ----
# Keep the original residual limits. Require nonnegative normalized
# weights and effective size at least 500 and at least 2% of the selected
# population. Keep the diagnostic even when the effect is withheld.
tests[,ess_ratio:=ESS/n_selected]
tests[,later_rule:=first_rule & min_weight>=0 & abs(weight_sum-1)<1e-8 &
                   ESS>=500 & ess_ratio>=.02]
outcomes <- merge(effects[,c(keys,"outcome","supported","effect"),with=FALSE],
                  tests[,c(keys,"step","panel","stage","printed","first_rule","later_rule"),with=FALSE],
                  by=keys,all=TRUE)
stopifnot(nrow(outcomes)==nrow(tests)*3L,all(outcomes$supported==outcomes$later_rule),
          all(is.na(outcomes$effect)==!outcomes$later_rule))
print(tests[,.(fits=.N,pass_initial=sum(first_rule),pass_later=sum(later_rule)),by=stage])
print(tests[later_rule==FALSE,.(chip_split,dna_test,imbalance,ESS,ess_ratio,first_rule)])
write_precise(tests,file.path(out,"models.tsv"))
write_precise(outcomes[order(step,outcome)],file.path(out,"outcomes.tsv"))
write_precise(residual[order(-abs(weighted))],file.path(out,"first_residuals.tsv"))
cat(sum(outcomes$printed),"effects reached the console.",
    sum(outcomes$supported),"supported values under the later rule. Saved in",out,"\n")
