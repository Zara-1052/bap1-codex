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
compare_tables("29a7_sources",new("consensus_sources.tsv"),old("consensus_sources.tsv"),"path")
compare_tables("29a7_coverage",new("consensus_coverage.tsv"),old("consensus_coverage.tsv"),
               c("mark","genotype","source"))
compare_tables("29a7_sites",new("consensus_sites.tsv.gz"),old("consensus_sites.tsv.gz"),"landmark")
compare_tables("29a8_sources",new("plot_sources.tsv"),old("plot_sources.tsv"),"path")
# Binary64 correlations and covariances over several thousand peaks
# permit 2e-12 absolute error. Source assignments, ranks leading to
# the reciprocal top score and all signs must agree.
continuous <- c("rho","r","residual_r")
compare_tables("29a8_correlations",new("plot_correlations.tsv"),old("plot_correlations.tsv"),
               c("plot","file"),continuous,atol=2e-12,
               thresholds=setNames(rep(list(0),length(continuous)),continuous))
compare_tables("29a8_leaders",new("plot_best.tsv"),old("plot_best.tsv"),"plot",
               c(continuous,"margin","second"),atol=2e-12,
               thresholds=list(margin=0,rho=0,residual_r=0))
print(new("plot_best.tsv")[,.(files=.N,reciprocal=sum(reciprocal),same=sum(genotype_matches),
          minimum_margin=min(margin)),by=mark])
print(new("unmatched_summits.tsv")[version=="samplesheet"])
