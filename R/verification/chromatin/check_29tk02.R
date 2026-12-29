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
out <- "29_trimethyl/tables"
folder <- file.path(Sys.getenv("BAP1_TRI_REPLAY"),"profiles")
# A signed log is computed from two group means and a stored
# scalar. Require 1e-10 agreement with every original sign and
# explicit equality for all chromosome draws.
records <- list()
for (panel in c("genes","blocks")) {
  data <- readRDS(file.path(out,paste0(panel,"_profiles.rds")))
  for (name in names(data$values)) {
    current <- data$values[[name]]
    file <- file.path(folder,paste0(panel,"_",name,".profile"))
    values <- readBin(file,numeric(),n=length(current)+1L,endian="little")
    stopifnot(length(values)==length(current))
    original <- matrix(values,nrow(current),byrow=TRUE)
    j <- which.max(abs(current-original))
    row <- arrayInd(j,dim(current))[1L,1L]
    records[[length(records)+1L]] <- data.table(panel,profile=name,n=length(values),negative=sum(current<0),
         changed_signs=sum(sign(current)!=sign(original)),largest=max(abs(current-original)),
         id=data$features$id[row],track=colnames(current)[arrayInd(j,dim(current))[1L,2L]])
  }
}
records <- rbindlist(records)
print(records)
write_precise(records,"verification/chromatin/29tk02_signed_values.tsv")
stopifnot(max(records$largest)<1e-10,all(records$changed_signs==0L))
draws <- readRDS("29_me1_prediction/tables/chromosome_draws.rds")
original <- readBin(file.path(folder,"prediction_draws.bin"),integer(),n=length(draws)+1L,size=4L,endian="little")
stopifnot(length(original)==length(draws),all(original==as.vector(t(draws))))
cat(nrow(draws),"chromosome draws match\n")
