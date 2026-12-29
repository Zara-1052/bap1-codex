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
out <- "29_coding/tables"
source("29_coding/gene_regions.R")
# The raw BED endpoints, keys, transcript multiplicities, gene IDs,
# overlap decisions, widths and adjusted-call flags must be exact.
# Permit 2e-14 for parsing the archival pandas decimal re-export
# of already specified floats, including its 15-16 digit truncation.
files <- list(sources="label",versions=c("version","subset"),candidates=c("version","bed","max_gap"),
    intervals=coordinates,autosomes=coordinates,interpretation=c("pop","attribute"),masks="key",
    mask_counts=c("scope","mask"),length_groups="width_group",status=coordinates,
    examples=c("symbol",coordinates))
for (label in names(files)) {
  filename <- paste0("h3k27me1_",label,".tsv",if(label %in% c("intervals","autosomes","status"))".gz" else "")
  x <- new(filename)
  y <- old(filename)
  continuous <- intersect(c("Conc","Conc_ctrl","Conc_mut","Fold","p.value","FDR","median","M10_reciprocal_max",
           "M25_reciprocal_max","fraction_of_gene","fraction_of_interval"),names(y))
  compare_tables(paste0("29c_",label),x,y,files[[label]],continuous,atol=2e-14,
                 thresholds=list(Fold=0,FDR=.05,M10_reciprocal_max=.8,M25_reciprocal_max=.8))
}
for (label in c("overlaps","segments","long_segments","references")) {
  filename <- paste0("coding_",label,".tsv.gz")
  x <- new(filename)
  y <- old(filename)
  compare_tables(paste0("29c_coding_",label),x,y,intersect(c("scope","id",coordinates),names(x)),
      intersect(c("Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR","fraction"),names(x)),
      atol=2e-14,thresholds=list(Fold=0,FDR=.05,fraction=.5))
}
sources <- old("coding_long_sources.tsv")
stopifnot(identical(basename(new("coding_long_sources.tsv")$path),basename(sources$path)),
          all(fingerprint(sources$path)==sources$hash))
print(new("h3k27me1_interpretation.tsv")[pop=="figS5"])
cat("Every long-gene reference hash and all masked interval coordinates checked.\n")
