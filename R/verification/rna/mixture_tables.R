# Shared comparison paths for the CG mixture critique.
source("verification/rna/check_table.R")
source("62_mixture_critique/dna_inputs.R")
reference62 <- "../reviews/mixture_critique/results"
prior62 <- "../investigations/direction/results"
read62 <- function(name,folder=out) {
  file <- file.path(folder,name)
  if (endsWith(name,".rds")) return(readRDS(file))
  read.delim(file,check.names=FALSE,na.strings=c("","NA"),comment.char="")
}
check62 <- function(name,observed=read62(name),expected=read62(name,reference62),key=NULL,
                    fitted=FALSE,signed=c("change","B_minus_A","gap","effect","delta_A","delta_B"),
                    exact=c("chrom","position","start","end","screen","rank","sites","coverage",
                            "n","windows","dyads","calls","total","pct","one","two")) {
  compare_sheet(observed,expected,name,key=key,hits=character(),signed=signed,exact=exact,
                atol=if (fitted) 1e-9 else 1e-12,rtol=if (fitted) 1e-9 else 5.01e-12)
}
