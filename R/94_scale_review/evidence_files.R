# 94_scale_review/evidence_files.R
# The historical search is a set of local snapshots. These sections
# make no new requests to literature services.
source("94_scale_review/scale_inputs.R")
study <- "../reviews/opus_audit/norm_literature"
primary <- file.path(study,"logs")
followup <- file.path(study,"verify/logs")
evidence <- file.path(project,"sources")
dir.create(evidence,showWarnings=FALSE)
registry <- read.delim(file.path(study,"references.tsv"),sep="\t",quote="",comment.char="",
                 na.strings=c("","NA"),colClasses="character",check.names=FALSE)
stopifnot(!anyDuplicated(registry$id))
load_lines <- function(file,dir=primary) readLines(file.path(dir,file),encoding="UTF-8",warn=FALSE)
source_table <- function(d,name) write_precise(d,file.path(evidence,name))
sha <- function(x) vapply(x,digest::digest,character(1),algo="sha256",serialize=FALSE,USE.NAMES=FALSE)
# Match DOI, PMID and PMCID independently. Keep an unmatched search
# result, and stop if present identifiers lead to competing sources.
resolve <- function(doi,pmid,pmcid) {
  lookup <- function(x,field) {
    x[x %in% c("","None","NA")] <- NA_character_
    registry$id[match(tolower(x),tolower(field),incomparables=NA_character_)]
  }
  ids <- cbind(lookup(doi,registry$doi),lookup(pmid,registry$pmid),lookup(pmcid,registry$pmcid))
  apply(ids,1,function(row) {
    assignments <- unique(row[!is.na(row)])
    if (length(assignments)>1L) {print(assignments);stop("Competing identifiers")}
    if (length(assignments)) assignments else NA_character_
  })
}
