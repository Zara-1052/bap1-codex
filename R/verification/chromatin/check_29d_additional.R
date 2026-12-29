source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_polycomb/chromosome_prediction.R")
# The two command-line alternatives were defined without saved scores.
# Check site sets against primary controls and exact active subset keys.
# Recalculate each score on prediction traces and chromosome residual sums.
pieces <- list()
for (population in c("ub_any","ub_in_ac_loss")) for (kind in c("tree","ridge")) {
  out <- file.path(prediction_root,"additional",population,kind,"recorded")
  d <- new("folds.tsv")
  a <- readRDS(file.path(prediction_root,"gain_inputs.rds"))
  eligible <- a$f_adequate & (population=="ub_any" | (a$epi_ac & a$ac_loss))
  stopifnot(identical(a$landmark[eligible],d$landmark),identical(d$held,d$chrom %in% heldout))
  for (scope in c("training","holdout")) {
    fit <- readRDS(file.path(out,paste0(scope,".rds")))
    tr <- fit$traces
    stopifnot(identical(tr$landmark,d[included & held==(scope=="holdout"),landmark]))
    recalc <- fit$by_chrom[,.(n=sum(n),q2=1-sum(sse)/sum(sst)),by=.(model,outcome)]
    recorded <- fit$scores[,.(model,outcome,n,q2)]
    label <- paste("29d_additional",population,kind,scope,sep="_")
    compare_tables(label,recalc,recorded,c("model","outcome"),"q2",atol=5e-14)
    for (i in seq_len(nrow(recorded))) {
      term <- recorded[i]
      id <- paste(term$model,term$outcome,sep="__")
      value <- tr[[term$outcome]]
      predicted <- tr[[id]]
      stopifnot(abs(1-mean((predicted-value)^2)/mean((value-mean(value))^2)-term$q2)<5e-14)
    }
    pieces[[label]] <- data.table(population,kind,scope,n=nrow(tr),outcomes=nrow(recalc))
  }
}
print(rbindlist(pieces))
write_precise(rbindlist(pieces),"verification/chromatin/fields/29d_additional.tsv")
