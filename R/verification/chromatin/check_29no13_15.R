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
out <- "29_normal_reference/tables"
# The historical direct refits require the estimate and both
# interval endpoints within 1e-8. Keep all three for the audit.
file <- "normal_verify_confirmed.tsv"
id <- c("group","metric","pair","method","term")
compare_tables("29no13_ols",new(file),old(file),id,c("estimate","maximum_error"),1e-8)
file <- "normal_verify_validation.tsv"
compare_tables("29no13_matched",new(file),old(file),c("metric","rule","marker"),
                 c("estimate","maximum_error"),1e-8)
all <- new("refitted_intervals.tsv")
lhs <- all[!is.na(group),c(id,"estimate","low","high"),with=FALSE]
rhs <- old("normal_course_effects.tsv")[!population %in% c("interior","sites"),
        .(group=population,metric=mode,pair=assignment,method,term,estimate,low,high)]
compare_tables("29no13_intervals",lhs,rhs,id,c("estimate","low","high"),1e-8,
               thresholds=list(low=0,high=0))
lhs <- all[!is.na(rule),.(metric,rule,marker,estimate,low,high)]
rhs <- old("normal_matched_effects.tsv")[population=="long" & comparison=="original" & outcome!="adult_minus_early",
               .(metric=scale,rule,marker=outcome,estimate,low,high)]
compare_tables("29no13_matched_limits",lhs,rhs,c("metric","rule","marker"),c("estimate","low","high"),
          1e-8,thresholds=list(low=0,high=0))
file <- "normal_site_counts.tsv.gz"
compare_tables("29no14_counts",new(file),old(file),"landmark")
file <- "normal_site_verification.tsv"
compare_tables("29no14_effects",new(file),old(file),c("scale","method"),
    c("estimate","low","high","max_abs_error"),1e-8,thresholds=list(estimate=0,low=0,high=0))
file <- "normal_reference_pairs.tsv"
fields <- c("rho_vs_both","normal_pearson","estimate","P63","P78")
compare_tables("29no15_pairs",new(file),old(file),c("group","p12","p94","term"),
             fields,1e-10,thresholds=list(estimate=0,P63=0,P78=0))

