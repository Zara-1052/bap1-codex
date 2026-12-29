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
# Demand exact split targets and row IDs. glm.fit versus statsmodels
# overlap weights have a 1e-10 absolute limit. For derived quantities
# use 1e-9 + 1e-10 relative to allow for reciprocal squared mass.
out <- "29_visibility/tables"
source_dir <- Sys.getenv("BAP1_K36_REPLAY")
index <- record(source_dir,"fits.tsv")
fields <- c("region","population","driver","baseline")
audit <- list()
for (type in c("center","flanks")) {
  prefix <- paste0("k36_metrics_",type,"_")
  pooled <- paste0(prefix,"weights.tsv.gz")
  w <- if (type=="center") c("upper","lower") else c("left","right")
  compare_tables(paste0("29v16_",type,"_pooled"),new(pooled),old(pooled),
           c(fields,"landmark"),w,atol=1e-10,thresholds=setNames(list(0,0),w))
  support <- paste0(prefix,"support.tsv.gz")
  x <- new(support)
  y <- old(support)
  vals <- setdiff(names(y),c(fields,"split","selected","control","verified","total","eligible",
                       "n_upper","n_lower","n_left","n_right"))
  compare_tables(paste0("29v16_",type,"_support"),x,y,c(fields,"split"),vals,atol=1e-9,rtol=1e-10,
             thresholds=list(chosen_gap=0,check_gap=0,positive_mass=.5))
  bad <- paste0(prefix,"unsupported.tsv")
  stopifnot(!nrow(old(bad)),!nrow(new(bad)),setequal(names(old(bad)),names(new(bad))))
  fits <- readRDS(file.path(out,paste0(prefix,"selections.rds")))
  for (version in fits) {
    ids <- index[version$stamp,on=fields][order(split)]
    stopifnot(all(ids$split==0:35))
    for (j in seq_along(version$picks)) {
      q <- version$picks[[j]]
      record_id <- ids$record[j]
      cells <- ids$n[j]
      path <- file.path(source_dir,paste0(record_id,".bin"))
      original <- matrix(readBin(path,"double",n=4*cells,endian="little"),ncol=4L)
      stopifnot(length(q$landmark)==cells)
      if (ids$columns[j]!=paste(q$terms,collapse=",")) {
        print(q$terms)
        stop("Check terms ",record_id," ",ids$columns[j])
      }
      if (any(paste0("ub_",original[,1])!=q$landmark | original[,2]!=q$target))
        stop("Selection discrepancy at fit ",record_id)
      err <- max(abs(cbind(q$upper,q$lower)-original[,3:4]))
      audit[[as.character(record_id)]] <- cbind(ids[j,!"columns"],max_error=err)
    }
  }
}
t <- rbindlist(audit)
write_precise(t,"verification/chromatin/29v16_fit_assignments.tsv.gz")
stopifnot(!anyDuplicated(t$record),setequal(t$record,index$record),max(t$max_error)<1e-10)
cat(nrow(t),"fits and",sum(t$n),"selected rows, all IDs, orientations and term names",
    "identical. Largest weight error",max(t$max_error),"\n")
