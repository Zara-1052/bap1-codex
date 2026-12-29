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
out <- "29_polycomb/tables/screen"
# The feature ranks are calculated on binary64 inputs, even when a
# predictor is discrete. Decile thresholds tolerate binary64 interpolation
# at 3e-14 relative and 2e-14 absolute. The original outcome means used
# binary32 accumulators. Allow 2e-6 absolute or relative for those,
# and 2e-6 for the explicitly single-precision distance correlations.
by <- c("group","target","feature")
x <- new("screen_associations.tsv")
y <- old("screen_associations.tsv")
main <- setdiff(names(x),c("meanlo","meanhi"))
compare_tables("29b7_associations",x[,..main],y[,..main],by,c("rho","r","p10","p90"),
               atol=2e-14,rtol=3e-14,thresholds=list(r=0,rho=0))
means <- c(by,"meanlo","meanhi")
compare_tables("29b7_extremes",x[,..means],y[,..means],by,c("meanlo","meanhi"),
               atol=2e-6,rtol=2e-6,thresholds=list(meanlo=0,meanhi=0))
traces <- new("screen_traces.tsv.gz")
compare_printed("29b7_traces",traces,old("screen_traces.tsv.gz"),"landmark","%.7g",
               setdiff(names(traces),c("landmark","chrom","center","epi_me3","epi_me3_mut","nref","tss_dist")))
z <- new("early_associations.tsv")
print(z[group=="all" & target=="me3_d" & feature %in% c("e_zac_d","e_zub_d"),
         .(version,feature,n,original,rho,change)])
x <- new("screen_distance.tsv")
y <- old("screen_distance.tsv")
by <- c("a","b","group","local","remote")
compare_tables("29b8_distance",x[,!"r"],y[,!"r"],by,"rho",atol=2e-14,thresholds=list(rho=0))
compare_tables("29b8_pearson",x[,!"rho"],y[,!"rho"],by,"r",atol=2e-6,thresholds=list(r=0))
