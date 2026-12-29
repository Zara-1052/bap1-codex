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
out <- "29_visibility/tables"
replayed <- Sys.getenv("BAP1_MASK_REPLAY")
# On the bounded scales require 1e-10 through independent rank
# projection and omission limits and exact zero-crossing decisions.
for (suffix in c("levels.tsv.gz","correlations.tsv","thinning.tsv","effects.tsv")) {
  name <- paste0("k36_visibility_",suffix)
  x <- new(name)
  y <- old(name)
  id <- sub("[.].*","",suffix)
  key <- if (id=="levels") c("key","population") else c("assay","group","adjustment","population")
  if (id=="effects") key <- c(key,"contrast")
  vals <- setdiff(names(y),c(key,"chrom","start","end","bp","n","trials"))
  zero <- if (id=="levels") list() else setNames(as.list(rep(0,length(vals))),vals)
  compare_tables(paste0("29v14_",id),x,y,key,vals,atol=1e-10,thresholds=zero)
}
if (nzchar(replayed)) {
  compare_tables("29v15_ranks",new("rank_checks.tsv"),record(replayed,"rank_checks.tsv"),c("population","omitted"))
  keys <- c("population","assay","group","adjustment","omitted")
  compare_tables("29v15_omit",new("rank_omissions.tsv.gz"),record(replayed,"rank_omissions.tsv.gz"),
                 keys,"rho",atol=1e-10,thresholds=list(rho=0))
  cat("All 40 sets of doubled integer ranks and all omission correlations checked.\n")
} else cat("Archived results only. Set BAP1_MASK_REPLAY after running replay_29v12.py for exact ranks.\n")
