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
source("29_polycomb/active_loci.R")
out <- prediction_root
matched <- readRDS(file.path(out,"matched_sites.rds"))
p <- file.path(reference,"rebalance/d.parquet")
# Rebalancing exported an extended version of this table. Check all
# current columns here. Additional fields are checked with their own
# source calculations below. Allow binary64 elementary-function rounding.
before <- as.data.table(read_parquet(p,names(matched)))
stopifnot(identical(matched$landmark,before$landmark))
fields <- c("lnref","lntss","lntss_coding","lnwidth","f_lnref")
compare_tables("29d1_sites",matched,before,"landmark",fields,atol=1e-14,thresholds=setNames(rep(list(0),5),fields))
for (name in c("tree","ridge","first")) {
  labels <- new(paste0(name,"_variables.tsv"))
  study <- if (name=="first") "ridge" else name
  locations <- if (name=="first") "screen_first/training" else c("training","holdout")
  for (tag in locations) {
    filename <- paste0(tag,"_active_",study)
    y <- old(paste0(filename,"_variables.tsv"))
    if (!all(y$model==labels$model & y$feature==labels$feature)) stop("Predictor order in ",filename)
    key <- gsub("/","_",filename)
    compare_tables(paste0("29d2_",key),labels,y,c("model","feature"))
    sites <- fread(file.path(reference,paste0(filename,"_traces.tsv.gz")),select=c("landmark","chrom"))
    expected <- new("folds.tsv")[included & held==(tag=="holdout"),.(landmark,chrom)]
    stopifnot(identical(sites$landmark,expected$landmark))
    compare_tables(paste0("29d2_",key,"_sites"),expected,sites,"landmark")
  }
}
print(new("omitted_comparisons.tsv"))
