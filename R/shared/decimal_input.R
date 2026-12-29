# shared/decimal_input.R
# Read and reparse decimal columns using the source study's file decoder.
# Each text round trip corresponds to an actual handoff through a TSV.
# Site selection and column assignment stay in the calling R section.
source("shared/formats.R")
tsv_decimal <- function(path,columns=NULL) {
  pandas <- reticulate::import("pandas",convert=FALSE)
  keep <- if (is.null(columns)) NULL else as.list(columns)
  reticulate::py_to_r(pandas$read_csv(path,sep="\t",usecols=keep,keep_default_na=FALSE,
                                      na_values=list("NA","")))
}
reparse_decimal <- function(values) {
  pandas <- reticulate::import("pandas",convert=FALSE)
  io <- reticulate::import("io",convert=FALSE)
  raw <- reticulate::r_to_py(as.data.frame(values))
  text <- raw$to_csv(sep="\t",index=FALSE,na_rep="NA")
  reticulate::py_to_r(pandas$read_csv(io$StringIO(text),sep="\t",keep_default_na=FALSE,na_values=list("NA")))
}
