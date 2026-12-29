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
out <- "29_polycomb/tables/landmarks"
compare_tables("29b1_hashes",new("additional_inputs.tsv"),old("additional_inputs.tsv"),"path")
for (tag in c("ub","ac","atac","genes")) {
  fresh <- readRDS(file.path(out,paste0(tag,"_anchor.rds")))
  orig <- as.data.table(read_parquet(file.path(retained,paste0(tag,"_anchor.parquet"))))
  if (!setequal(names(fresh),names(orig))) {
    print(list(extra=setdiff(names(fresh),names(orig)),missing=setdiff(names(orig),names(fresh))))
    stop(tag)
  }
  stopifnot(identical(fresh$landmark,orig$landmark),identical(fresh$chrom,orig$chrom))
  # R/Python binary64 and intermediate text may differ by a few
  # ulps after logarithms and arithmetic. No tolerance on sites,
  # counts, rank assignments, signs, FDR calls or missing values.
  continuous <- intersect(names(orig),c("Fold","FDR","Conc","Conc_ctrl","Conc_mut","historic_Fold","historic_FDR",
                         grep("(^e?_?pc_|^rna_)",names(orig),value=TRUE)))
  thresholds <- setNames(lapply(continuous,function(name) {
    if (name %in% c("FDR","historic_FDR")) c(0,.05) else 0
  }),continuous)
  compare_tables(paste0("29b1_",tag),fresh,orig,"landmark",continuous,atol=3e-14,rtol=2e-14,thresholds=thresholds)
  rank_counts <- rbindlist(lapply(continuous,function(field) {
    x <- fresh[[field]]
    y <- orig[[field]]
    data.table(field,n=length(x),numeric_changes=sum(x!=y,na.rm=TRUE),
       rank_changes=sum(rank(x,na.last="keep")!=rank(y,na.last="keep"),na.rm=TRUE))
  }))
  print(rank_counts[numeric_changes>0L])
  fwrite(rank_counts,file.path("verification/chromatin/fields",paste0("29b1_",tag,"_ranks.tsv")),sep="\t")
  stopifnot(!any(rank_counts$rank_changes>0L))
}
