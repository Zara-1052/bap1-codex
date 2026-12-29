# Verification only. The R tables quote text and 17-digit numerical
# strings. Compare quoted and unquoted files after a single text parse.
library(data.table)
setDTthreads(1L)
source("verification/rna/check_table.R")
panel_source <- "../investigations/polycomb/results"
read_panel_check <- function(path) {
  as.data.frame(fread(path,sep="\t",colClasses="character",na.strings=c("NA",""),
                      quote="\"",check.names=FALSE,header=TRUE))
}
panel_check <- function(name,folder="29_marker/tables",reference=panel_source,
                        label=name,key=NULL,exact=character(),atol=1e-12,rtol=1e-12,
                        signed=c("estimate","Fold","difference","diff","low","high","chr_low","chr_high")) {
  observed <- read_panel_check(file.path(folder,name))
  expected <- read_panel_check(file.path(reference,name))
  compare_sheet(observed,expected,label,key=key,exact=exact,atol=atol,rtol=rtol,
                hits=c("FDR","q","qvalue"),signed=signed)
}
