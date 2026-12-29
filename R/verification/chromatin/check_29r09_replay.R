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
# The main table supplies jackknife limits, not the weights or rates
# from individual omissions. Compare each refit and every fixed mask.
out <- "29_raw/tables"
archive <- Sys.getenv("BAP1_RING_REPLAY")
if (!nzchar(archive)) stop("Run replay_29r09.py with a new BAP1_RING_REPLAY first")
compare_tables("29r07_masks",new("ring_omissions.tsv.gz"),record(archive,"masks.tsv.gz"),"landmark")
w <- readRDS(file.path(out,"ring_risk_weights.rds"))
compare_tables("29r09_weights",w,record(archive,"site_weights.tsv.gz"),c("model","omitted","landmark"),
               c("w_new","w_rest"),atol=1e-10,thresholds=list(w_new=0,w_rest=0))
x <- new("ring_risk_omissions.tsv.gz")
keys <- c("model","feature","omitted")
fields <- setdiff(names(x),c(keys,"n_new","n_rest","n_positive_new","n_positive_rest"))
compare_tables("29r09_omissions",x,record(archive,"omission_estimates.tsv.gz"),keys,fields,
              atol=2e-8,rtol=2e-10,thresholds=list(relative=1))
