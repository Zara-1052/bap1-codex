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
out <- "29_ub_dependence/tables"
source("shared/measurements.R")
# Native per-track summaries were exported as the shortest
# float32 strings. Require bitwise identity in the original
# type, 1e-12 for logs and hidden fractions and exact decisions.
for (panel in c("primary","external","acetyl","access","amount","flat")) {
  name <- if (panel=="flat") "flat_positions.tsv.gz" else paste0("cross_",panel,"_positions.tsv.gz")
  x <- new(name)
  y <- old(name)
  stopifnot(identical(x$landmark,y$landmark))
  single <- intersect(names(y),c("ac_c","ac_d","ub_c","ub_d","e_me3_c","me3_c","me3_d","k36me2_d",
         "gc","n_ub_c","n_ub_d","n_ac_c","n_ac_d","atac_c"))
  x[,(single):=lapply(.SD,float32),.SDcols=single]
  y[,(single):=lapply(.SD,float32),.SDcols=single]
  compare_tables(paste0("29x01_",panel),x,y,"landmark",intersect(names(y),c("lnref","lntss","hidden","pc_c")),1e-12)
  d <- new(paste0(panel,"_eligibility.tsv.gz"))
  stopifnot(!anyDuplicated(d$landmark),all((!is.na(d$included) & d$included)==(d$landmark %in% y$landmark)))
}
for (age in c("early","adult")) {
  prefix <- paste0("flat_",age,"_")
  x <- new(paste0(prefix,"sources.tsv"))
  y <- old(paste0(prefix,"sources.tsv"))
  compare_tables(paste0("29x02_",age,"_sources"),x,y,"key")
  name <- paste0(prefix,"counts.tsv.gz")
  compare_tables(paste0("29x02_",age,"_counts"),new(name),old(name),c("landmark","mode","scope"))
}
cat("Verified both cohorts at both widths in four count rules.\n")
