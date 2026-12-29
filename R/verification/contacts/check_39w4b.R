# Rscript verification/contacts/check_39w4b.R from research/R
# Compare to all eight fields printed by the historical awk expression.
# Retain 37fg tolerances for the reported percentages, 2e-9 absolute
# plus 1e-10 relative for log inversion and Welch quantiles. Allocation
# decisions, inclusion of zero, missingness and identities are exact.
source("verification/contacts/compare.R")
folder <- "39_trans/tables/zhao"
path <- "../reviews/opus_audit/astra_trans/verify/logs/astra_lab100_rows.log"
raw <- readLines(path)
stopifnot(length(raw)==35L,raw[34]=="exit 0",
          grepl("print $2,$3,$4,$5,$12,$13,$14,$25",raw[2],fixed=TRUE))
observed <- fread(file.path(folder,"selected_preferences.tsv"),na.strings="NA")
archived <- fread(text=paste(raw[4:33],collapse="\n"),sep=" ",header=FALSE,na.strings="NA")
setnames(archived,strsplit(sub("^columns: ","",raw[3])," ",fixed=TRUE)[[1]])
links <- fread(file.path(folder,"preference_comparisons.tsv"),na.strings="NA")
alternate <- links[,.(scale,metric,contrast,test,percent=audit_pct,
       percent_lo=audit_lo,percent_hi=audit_hi,allocation_fraction=audit_p)]
check <- function(x,label) {
  current <- copy(x)
  old <- copy(archived)
  for(tab in list(current,old)) {
    tab[,positive:=percent>0]
    tab[,includes_zero:=percent_lo<=0 & percent_hi>=0]
  }
  check_columns(current,old,label,tolerance=2e-9,relative=1e-10,
                exact=c("allocation_fraction","positive","includes_zero"))
}
checks <- list(check(observed,"chapter 37"),check(alternate,"chapter 39"))
stopifnot(nrow(links)==30L,sum(is.na(links$allocation_fraction))==18L)
write_comparisons(checks,"39w4b.tsv")
