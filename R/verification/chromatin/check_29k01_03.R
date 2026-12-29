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
out <- "29_k36/tables"
# Direct R score export and multiplicative scales were saved with
# 15 significant digits. Correlations are double precision across
# tens of thousands of regions. Allow 2e-11 absolute for ordered
# partial-bin sums and correlation reduction. Best matches exact.
stopifnot(digest::digest(file="/data2/codex/work/downloads/lab_records/F0AGU51MFU1.xlsx",
              algo="sha256")=="bd0278ce580407a9d2b9063f5f37f1ec4ddfd7e09a006988819fb2c3033cda3b")
x <- new("k36me3_dba.tsv.gz")
y <- record(retained,"k36me3_dba.tsv.gz")
compare_tables("29k01_dba",x,y,c("chrom","start","end"),tail(names(x),12),rtol=6e-15)
compare_tables("29k01_normalization",new("k36me3_normalization.tsv")[,!"max_deviation"],
               old("k36me3_normalization.tsv"),"sample","factor",rtol=6e-15)
compare_tables("29k02_labels",new("k36_metadata.tsv"),old("k36_metadata.tsv"),"track")
compare_tables("29k02_inputs",new("k36_input_files.tsv"),old("k36_input_files.tsv"),"path")
compare_tables("29k03_fingerprints",new("k36_fingerprints.tsv"),old("k36_fingerprints.tsv"),
               c("mark","dba_id","track"),"r",atol=2e-11)
cat("All original score columns and all 288 fingerprint correlations verified.\n")
