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
out <- "29_position/tables"
for (stage in c("initial","all")) {
  folder <- if (stage=="initial") reference else file.path(Sys.getenv("BAP1_POSITION_REPLAY"),"all")
  # Use the earlier independent refit's 1e-8 threshold for the
  # estimates and interval endpoints. Check all assignments and df.
  prefix <- paste0("pair_verify_",stage,"_")
  file <- paste0(prefix,"held.tsv")
  compare_tables(paste0("29ps07_",stage),new(file),record(folder,file),"split",
                  c("maximum_error","H3K36me2","H3K36me3"),1e-8,
                  thresholds=list(H3K36me2=0,H3K36me3=0))
  file <- paste0(prefix,"out.tsv")
  compare_tables(paste0("29ps08_",stage),new(file),record(folder,file),c("marker","setting"),
                c("estimate","maximum_error"),1e-8,thresholds=list(estimate=0))
  original <- record(folder,paste0("pair_shares_",stage,"_effects.tsv"))[
         comparison=="position" & zero=="half" & outcome!="adult_minus_early",
         .(marker=outcome,setting,estimate,low,high,df)]
  updated <- new(paste0(prefix,"intervals.tsv"))[,.(marker,setting,estimate,low,high,df)]
  compare_tables(paste0("29ps08_",stage,"_ci"),updated,original,c("marker","setting"),
         c("estimate","low","high"),1e-8,thresholds=list(estimate=0,low=0,high=0))
}

