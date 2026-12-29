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
k <- c("population","rule")
labels <- c("assignment","baseline","validation")
name <- "timing_split.tsv.gz"
a <- new(name,chars=labels)
b <- old(name,chars=labels)
fields <- setdiff(names(a),c(k,"split",labels,"upper","lower"))
# As in the upstream six-pair models, overlap weight tolerance
# is 1e-10 and 2e-8 + 2e-10 relative for derived quantities.
# Enforce exact indices, split roles, counts and signs on held
# independent contrasts rather than signs of balanced-to-zero terms.
compare_tables("29h02_splits",a,b,c(k,"split"),fields,atol=2e-8,rtol=2e-10,
       thresholds=list(max_smd=1e-5,validation_k36=0,validation_tri=0,adult_K27=0,rna_held=0))
name <- "timing_weights.tsv.gz"
a <- new(name)
b <- old(name)
stopifnot(identical(a$landmark,b$landmark))
compare_tables("29h02_weights",a,b,c(k,"landmark"),c("upper","lower"),atol=1e-10,
               thresholds=list(upper=0,lower=0))
name <- "timing_support.tsv"
compare_tables("29h02_means",new(name),old(name),k,fields,atol=2e-8,rtol=2e-10)
name <- "timing_unsupported.tsv"
compare_tables("29h02_failures",new(name),old(name),c(k,"split"))
print(new("timing_support.tsv")[,.(population,rule,validation_k36,early_K27,adult_K27,rna_held)])
