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
out <- "29_timing/tables"
# Require exact control identities and the complete nine-digit
# signal handoff before comparing the scales. Tolerances follow
# the matched-library analysis in 29h04.
name <- "timing_reference_plot.tsv.gz"
a <- new(name)
b <- old(name)
stopifnot(identical(a$landmark,b$landmark))
compare_tables("29h05",a,b,"landmark")
for (kind in c("plot","raw")) {
  prefix <- paste0("timing_",kind,"_")
  name <- paste0(prefix,"ranges.tsv")
  compare_tables(paste0("29h06_ranges_",kind),new(name),old(name),c("mode","age","sample"),
       c("high","low","difference","narrower"),atol=2e-12,rtol=2e-13)
  name <- paste0(prefix,"scaled_libraries.tsv.gz")
  continuous <- c("upper","lower","ratio","probability","mean_rank","difference","median","span","persistent")
  compare_tables(paste0("29h06_samples_",kind),new(name),old(name),c("mode","population","rule","age","sample"),
       continuous,atol=2e-8,rtol=2e-10,thresholds=list(ratio=0,probability=0,mean_rank=0))
  name <- paste0(prefix,"scales.tsv")
  a <- new(name)
  keys <- c("mode","population","rule","statistic")
  fields <- setdiff(names(a),c(keys,"p12_n","adult_n"))
  compare_tables(paste0("29h06_estimates_",kind),a,old(name),keys,fields,atol=2e-8,rtol=2e-10,
       thresholds=list(interaction=0,low=0,high=0,early=0,adult=0,unpaired_low=0,unpaired_high=0))
  rank <- new(paste0(prefix,"rank_checks.tsv"))
  gap <- max(abs(as.matrix(rank[,.(sorted,rescaled,reversed)])-rank$exact))
  stopifnot(gap<1e-12)
  cat(kind,nrow(rank),"rank checks, largest direct-pair error",gap,"\n")
}
