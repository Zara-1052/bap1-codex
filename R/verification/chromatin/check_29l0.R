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
out <- "29_polycomb/tables/connected"
input <- readRDS(file.path(out,"four_input.rds"))
stored <- file.path(reference,"rebalance")
# Exact sample and site IDs, coordinate order, integer counts, binary32
# summaries and flags. Allow 1e-12 for decimal log inputs and signal
# means, and 1e-12 absolute plus 2e-14 relative for CPM or transformed
# double-precision measurements. Preserve signs for selection effects.
plan <- jsonlite::fromJSON(file.path(stored,"meta.json"))
columns <- c("landmark","chrom","center",setdiff(plan$common,"baseline_m"),
             "k36me2_ctrl","k36me2_change","k36me3_ctrl","k36me3_change","held_rna")
d <- as.data.table(read_parquet(file.path(stored,"d.parquet"),columns))
direct <- input$sites[,..columns]
stopifnot(identical(direct$landmark,d$landmark))
continuous <- c("Fold","Conc_ctrl","lnwidth","lnref","lntss","hidden","initial_rna","window_ctrl",
                "k36me2_ctrl","k36me2_change","k36me3_ctrl","k36me3_change","held_rna")
compare_tables("29l0_covariates",direct,d,"landmark",continuous,atol=1e-12,
               thresholds=list(k36me2_change=0,k36me3_change=0))
follow <- as.data.table(read_parquet(file.path(stored,"follow.parquet")))
compare_tables("29l0_follow",cbind(d[,.(landmark)],input$follow),cbind(d[,.(landmark)],follow),
               "landmark",names(follow),atol=1e-12,rtol=2e-14)
compare_tables("29l0_samples",new("libraries.tsv",chars="collection"),
   record(stored,"libraries.tsv",chars="collection"),c("assay","group_index","sample_index"))
a <- read_npz(file.path(stored,"arrays.npz"))
stopifnot(setequal(names(a),names(input$signals)))
check <- rbindlist(lapply(names(a),function(k) {
  x <- input$signals[[k]]
  y <- a[[k]]
  stopifnot(identical(dim(x),dim(y)),length(x)==length(y),all(!is.na(x)))
  if (k %in% c("landmark","chrom","center") || endsWith(k,"counts")) {
    stopifnot(all(x==y))
    return(data.table(name=k,n=length(y),max_gap=0,different=0L,beyond=0L))
  }
  error <- abs(x-y)
  data.table(name=k,n=length(y),max_gap=max(error),different=sum(error>0),
             beyond=sum(error>1e-12+2e-14*abs(y)))
}))
print(check)
fwrite(check,"verification/chromatin/29l0_arrays.tsv",sep="\t")
stopifnot(sum(check$beyond)==0)
cat("Checked all 18 arrays and the matching, sample and held-out input columns.\n")
