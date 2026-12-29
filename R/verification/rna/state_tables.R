# Chapter 61 agrees on all columns, including row order unless a key is supplied.
# The archived text precision is %.12g. Numeric ties, index fields, included loci
# and discrete calls are checked independently of model tolerances.
source("verification/rna/check_table.R")
source("shared/formats.R")
observed61 <- "61_state_mixture/tables"
archived61 <- "../investigations/state_mixture/results"
read61 <- function(name,folder=observed61) {
  path <- file.path(folder,name)
  if (grepl("[.]parquet$",path)) return(as.data.frame(read_parquet(path)))
  if (grepl("[.]rds$",path)) return(readRDS(path))
  read.delim(path,check.names=FALSE,comment.char="",na.strings=c("NA",""))
}
check61 <- function(name,observed=read61(name),expected=read61(name,archived61),key=NULL,
                    fitted=FALSE,signed=c("effect","lo","hi","march","july"),
                    exact=c("id","row","cre","order","position","end","start","panel_id",
                            "center","n","permutations","number")) {
  compared <- compare_sheet(observed,expected,name,key=key,exact=exact,hits=character(),
    signed=signed,atol=if (fitted) 1e-9 else 1e-12,rtol=if (fitted) 1e-9 else 5.01e-12)
  for (field in names(compared)[vapply(compared,is.factor,TRUE)]) compared[[field]] <- as.character(compared[[field]])
  compared
}
