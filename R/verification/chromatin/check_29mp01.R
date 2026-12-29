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
source("29_coding/gene_regions.R")
out <- "29_me1_prediction/tables"
x <- new("me1_predictor_basis.tsv.gz")
y <- old("me1_predictor_basis.tsv.gz")
meta <- new("me1_predictor_sources.tsv")
source <- old("me1_predictor_sources.tsv")
stopifnot(all(meta$sha256==fingerprint(meta$path)),all(meta$size==file.size(meta$path)),
    all(source$sha256==fingerprint(source$path)),all(source$size==file.size(source$path)),
    identical(basename(meta$path),basename(source$path)))
compare_tables("29mp01_fields",x,y,"id",setdiff(names(x),c("id","retained_bp")),1e-9,1e-11,
        thresholds=list(p12_RNA_ctrl=log2(100.5),adult_RNA_ctrl=log2(100.5)))
# For integer feature counts the density and retained length
# should recover exactly the same original numerator.
for (field in c("GC","CG","hidden","unresolved")) {
  observed <- x[[field]]*x$retained_bp
  original <- y[[field]]*y$retained_bp
  stopifnot(all(round(observed)==round(original)),max(abs(observed-round(observed)))<1e-7)
}
cat("Verified exact integer numerators, and",nrow(x),"gene-by-track and RNA profiles.\n")
