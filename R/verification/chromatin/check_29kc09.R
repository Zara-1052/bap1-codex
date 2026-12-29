source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_k36_context/tables/prediction"
scratch <- Sys.getenv("BAP1_CONTEXT_REPLAY")
corrected <- new("refit_corrected.tsv")
effects <- new("refit_historical_impact.tsv")
source <- rbindlist(lapply(c("normal","ub"),function(stage)
      cbind(stage=stage,record(scratch,paste0("propensity_verify_",stage,".tsv")))))
# Separate the independent refit's source limit from the
# precision of the comparison between the two implementations.
# A source-relative error depends on the program it was tested
# against. Preserve both in the result rather than conflate them.
key <- c("stage","training","testing","outcome","model")
values <- c("Q2","Q2_error","max_point_error","auc_refit","auc_recorded")
compare_tables("29kc09_corrected",corrected,source,key,values,1e-10,
             thresholds=list(max_point_error=1e-8,Q2_error=1e-8))
original <- effects[training=="all" & outcome=="mutant" & model=="sequence"]
stopifnot(nrow(original)==2L,all(abs(original$original_max-7.25362734877e-8)<1e-12))
print(original)
print(effects[,.(failed=sum(affected>0),affected=sum(affected),largest=max(original_max),
  max_delta_Q2=max(abs(delta_Q2)),max_delta_auc=max(abs(delta_auc)),new_ids=sum(switched),
  changed_count=sum(extra_peaks!=0)),by=stage])
write_precise(merge(source,corrected,by=key,suffixes=c("_source","_native")),
             "verification/chromatin/29kc09_original_and_native.tsv")

