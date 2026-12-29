# Rscript verification/rna/check_29m16.R
# Compare the separated display values to the exact original estimates.
source("verification/rna/marker_checks.R")
source("shared/precision.R")
reported <- fread(file.path(markers,"report_corrections.tsv"),colClasses=list(character=c("published","display")))
effects <- fread(file.path(panel_source,"marker_parts_initial_effects.tsv"))
k4 <- effects[first=="gain" & other=="other" & match=="position" & mark=="k4" & mode=="map30" &
              area=="other_interior_over_promoter" & group=="mut"]
me1 <- fread(file.path(panel_source,"marker_checked_initial_effects.tsv"))[first=="gain" & other=="other" &
    method=="raw" & population=="all" & mark=="me1" & mode=="map30" & scale=="ratio" & comparison=="ctrl"]
none <- fread(file.path(panel_source,"marker_checked_calls_rates.tsv"))[first=="gain" & other=="loss" &
    method=="raw" & population=="all" & measure=="same_mut_none"]
expected <- c(none$ratio,me1$high,k4$low,k4$high,k4$chr_low,k4$chr_high)
stopifnot(all(abs(reported$exact-expected)<1e-12),identical(reported$display,
    c("3.60","0.265","-4.02","-3.64","-3.95","-3.72")),sum(reported$changed,na.rm=TRUE)==3L)
print(reported)
# Record the first few rows that separate the early and final gain/loss
# models. Only one gain has unresolved sequence. This predictor is zero
# for every loss and all other gains. Its fitted logit approaches infinity.
d <- fread(file.path(markers,"marker_recovered.tsv.gz"))
special <- d[unresolved>0 & class %in% c("gain","loss")]
stopifnot(nrow(special)==1L,special$class=="gain")
weights <- function(folder,a,b) {
  first <- fread(file.path(folder,a))
  final <- fread(file.path(folder,b))
  compare <- function(x) x[other=="loss" & method!="raw"]
  joined <- merge(compare(first),compare(final),by=c("id","population","method"),all=TRUE,
                  suffixes=c("_pilot","_final"))
  stopifnot(all(joined[is.na(case_final),id]==special$id),!anyNA(joined$case_pilot))
  joined[,.(omitted=unique(special$M25_gene),old_weight=case_pilot[id==special$id],
            maximum_retained_change=max(abs(c(case_final-case_pilot,control_final-control_pilot)),na.rm=TRUE)),
         by=.(population,method)]
}
a <- weights("29_marker","historical/marker_calls_weights.tsv.gz","tables/marker_checked_calls_weights.tsv.gz")
b <- weights(panel_source,"marker_calls_weights.tsv.gz","marker_checked_calls_weights.tsv.gz")
ambiguities <- rbindlist(list(R=a,reference=b),idcol="implementation")
write_precise(ambiguities,"verification/rna/29m14_usp21.tsv")
print(ambiguities)
signs <- fread("verification/rna/29m14_sign_changes.tsv")
stopifnot(all(signs$first=="gain" & signs$other=="loss" & signs$method!="raw"))
cat("Magnitude of largest shift with sign disagreement",max(abs(c(signs$expected_shift,signs$observed_shift))),"\n")
