# Numeric criteria set before checking the paired and model tables.
# Contact means and library scores use 5e-12 absolute tolerance.
# Student limits and QR slopes use the age-comparison and model bounds
# (2e-9 + 2e-10 relative and 1e-9 + 1e-10 relative). Every membership,
# contrast sign, library assignment rank and interval decision is exact.
source("verification/contacts/compare.R")
source("shared/measurements.R")
archive <- "../investigations/polycomb/results"
out <- "29_contacts/tables"
scopes <- c("training","holdout","all")
outcome_files <- function(tag) {
  file <- paste0("pif_",tag,".tsv.gz")
  list(a=fread(file.path(out,file),na.strings="NA"),b=fread(file.path(archive,file),na.strings="NA"))
}
compare_effects <- function(tag,keys,model=FALSE) {
  pair <- outcome_files(tag)
  a <- pair$a
  b <- pair$b
  stopifnot(setequal(names(a),names(b)),identical(a[,..keys],b[,..keys]))
  if (startsWith(tag,"large_")) {
    short <- grep("^(me3|ub|ac|atac|ring|k36me2)_d_(low|high)$",names(b),value=TRUE)
    for (field in short) b[[field]] <- float32(b[[field]])
  } else short <- character()
  counts <- grep("^n($|_)|^n(high|low|chrom)$|_(gt|lt|rank_p)$|^(same_choice|different|opposite)$",
                 names(b),value=TRUE)
  limits <- grep("_(low|high)$",names(a),value=TRUE)
  limits <- limits[grepl("^(early|adult|difference|jack)_",limits)]
  decisions <- c("adult_effect","early_effect","difference",limits)
  for (field in decisions) {
    bad <- which(sign(a[[field]])!=sign(b[[field]]))
    if (length(bad)) {
      print(a[bad[1],c(keys,field),with=FALSE])
      print(b[bad[1],c(keys,field),with=FALSE])
      stop("Changed sign in ",tag," ",field)
    }
  }
  point <- check_columns(a,b,tag,fields=setdiff(names(b),limits),exact=c(keys,counts,short),
                         tolerance=if (model) 1e-9 else 5e-12,relative=if (model) 1e-10 else 1e-13)
  intervals <- check_columns(a,b,paste(tag,"intervals"),fields=limits,tolerance=2e-9,relative=2e-10)
  rbind(point,intervals)
}
