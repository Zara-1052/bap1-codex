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
out <- "29_polycomb/tables/support"
# Read density, rank ties and genotype calls are directly recomputed.
# Allow 3e-12 absolute for mean, residual and covariance ordering.
compare_tables("29a9_sources",new("extra_profile.tsv"),old("extra_profile.tsv"),"file")
compare_tables("29a9_crossmark",new("extra_correlations.tsv"),old("extra_correlations.tsv"),
               c("file","signal","genotype"),c("rho","mean_track","median_track"),atol=3e-12,thresholds=list(rho=0))
compare_tables("29a9_library",new("extra_library.tsv"),old("extra_library.tsv"),c("file","track"),
               c("rho","residual"),atol=3e-12,thresholds=list(rho=0,residual=0))
d <- new("extra_old_comparison.tsv")
initial <- readLines("../investigations/polycomb/logs/extra_library.log")
wrong <- abs(d$residual_gap)>1e-7*abs(d$residual_r)
stopifnot(all(wrong==!d$same_genotype),sum(wrong)==30L,nrow(d)==60L,
    any(grepl("Mismatched elements: 30 / 60",initial,fixed=TRUE)),
    any(grepl(sprintf("Max absolute difference among violations: %.7f",max(abs(d$residual_gap))),initial,fixed=TRUE)))
print(d[,.(comparisons=.N,max_difference=max(abs(residual_gap))),by=same_genotype])
