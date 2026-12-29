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
source("verification/chromatin/compare_29s.R")
source("shared/measurements.R")
out <- "29_marker_signals/tables"
folder <- file.path(Sys.getenv("BAP1_MARKER_REPLAY"),"grids")
side_check("29ms01_candidates","me1_proxy_candidates.tsv","track","assigned_rep",atol=1e-12,rtol=0)
x <- new("grid_checksums.tsv")
compare_tables("29ms02_complete_vectors",x,record(folder,"counts.tsv"),c("candidate","mode","chrom"))
cat(sum(x$n),"50 bp coverage values, matched by whole-vector checksums\n")
compare_tables("29ms02_qc",new("me1_proxy_grid_qc.tsv"),old("me1_proxy_grid_qc.tsv"),c("assay","mode","chrom"))
# The original correlations sum up to 3.2 million centered products
# by BLAS. Allow 1e-10 absolute last-digit error. Counts remain exact.
side_check("29ms02_grid","me1_proxy_grid.tsv",c("assay","candidate","mode","chrom"),
        measures=c("exclusive_rate","coverage_fraction","rho_level","rho_step","rho_residual"),
        signs=c("rho_level","rho_step","rho_residual"),atol=1e-10,rtol=0)
side_check("29ms02_summary","me1_proxy_summary.tsv",c("assay","candidate","mode"),
        measures=c("exclusive_rate","covered_rate","rho_level","rho_step","rho_residual"),
        signs=c("rho_level","rho_step","rho_residual"),atol=1e-10,rtol=0)
y <- old("me1_proxy_effects.tsv")
for (q in c("proxy_mean","proxy_median")) set(y,j=q,value=float32(y[[q]]))
compare_tables("29ms03_effects",new("me1_proxy_effects.tsv"),y,c("mode","population","measure"),
    c("fraction","mean","proxy_mean","median","proxy_median","std","rho","r"),atol=1e-12,
    thresholds=list(mean=0,median=0,r=0,rho=0))
values <- new("me1_proxy_sites_decimal.tsv.gz")
compare_tables("29ms03_sites",values,old("me1_proxy_sites.tsv.gz"),"landmark",
   names(values)[7:15],atol=1e-12,thresholds=setNames(rep(list(0),9L),names(values)[7:15]))
side_check("29ms04_support","me1_proxy_support.tsv",c("assay","mode","comparison"),
    c("hits","n","other_hits","other_n","n_draw"),c("diff","low","high"),atol=1e-12,rtol=0)
side_check("29ms04_shifts","me1_proxy_shifts.tsv",c("panel","variable"),
    c("n","nchrom","negative","positive","same_proxy_sign","n_draw"),c("mean","low","high"),atol=1e-12,rtol=0)

