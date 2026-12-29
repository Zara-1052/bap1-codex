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
# Compare all independent splits with the exact source assignments
# before averaging. Include the rejected held-out joint comparison
# and keep the two solver diagnostics distinct.
source("29_joint/relative_acquisition.R")
out <- "29_k36/tables/six"
folder <- Sys.getenv("BAP1_SIX_REPLAY")
if (!nzchar(folder)) stop("Run replay_29k18.py first in an empty BAP1_SIX_REPLAY")
records <- record(folder,"comparisons.tsv")
weights <- readRDS(file.path(out,"six_weights.rds"))
groups <- new("six_joint_members.tsv.gz")
failures <- old("six_unsupported.tsv")
keys <- c("scope","selection","mark","step","reason")
compare_tables("29k18_source_rejections",records[!is.na(reason),..keys],failures,keys)
checks <- list()
for (use in c("all","training","holdout")) {
  d <- joint_sites(use)
  a <- readRDS(file.path(out,paste0("six_splits_",use,".rds")))
  stopifnot(identical(d$landmark,a$landmark))
  for (i in which(records$scope==use)) {
    entry <- records[i]
    n <- entry$rows
    stream <- readBin(file.path(folder,paste0(entry$index,".bin")),"double",n=4L*n+1L,endian="little")
    stopifnot(length(stream)==4L*n)
    historical <- matrix(stream,ncol=4L)
    if (startsWith(entry$mark,"joint")) {
      definition <- sub("^joint_","",entry$mark)
      v <- groups[selection==entry$selection & rule==definition]
      v <- v[match(d$landmark,landmark)]
      picked <- which(v$upper | v$lower)
      name <- paste("joint",entry$selection,definition,sep="_")
      w <- weights[scope==use & contrast==name]
      if (is.na(entry$reason)) {
        stopifnot(identical(w$landmark,d$landmark))
        fitted <- as.matrix(w[picked,.(high,low)])
      } else {
        stopifnot(!nrow(w))
        fitted <- matrix(0,n,2L)
      }
      assignment <- cbind(picked,v$upper[picked],fitted)
    } else {
      name <- paste(entry$mark,entry$selection,sep="_")
      assignment <- as.matrix(a$arms[[name]][[entry$step+1L]])
    }
    if (nrow(assignment)!=n || any(assignment[,1:2]!=historical[,1:2]) ||
        any((assignment[,3:4]>0)!=(historical[,3:4]>0))) stop("Different split membership at ",entry$index)
    diff <- abs(assignment[,3:4]-historical[,3:4])
    largest <- which.max(diff)
    if (max(diff)>1e-10) stop("Different split weights at ",entry$index)
    checks[[i]] <- cbind(entry,data.table(max_gap=max(diff),id=d$landmark[assignment[(largest-1L)%%n+1L,1L]]))
  }
}
audit <- rbindlist(checks)
print(audit[,.(fits=.N,n=sum(rows),failed=sum(!is.na(reason)),max_gap=max(max_gap)),by=scope])
write_precise(audit,"verification/chromatin/fields/29k18_replay.tsv")
