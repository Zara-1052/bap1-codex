# From research/R   Rscript verification/rna/check_history_records.R
# Validate earlier report and output links alongside the seven-program
# comparison. Digests of archived files refer to the stored versions.
out <- "verification/rna"
load_record <- function(name) read.delim(file.path(out,paste0("history_",name,".tsv")),
                                       quote="",check.names=FALSE)
programs <- load_record("programs")
versions <- load_record("records")
reports <- load_record("reports")
images <- load_record("figure_versions")
stopifnot(!anyDuplicated(versions$object),all(nchar(versions$object)==40L))
confirm <- function(kind,rows) {
  expected <- versions[versions$kind==kind,]
  i <- match(rows$object,expected$object)
  stopifnot(nrow(rows)==nrow(expected),!anyNA(i),!anyDuplicated(i),
            identical(rows$source,expected$source[i]))
  if ("sha256" %in% names(rows)) stopifnot(identical(rows$sha256,expected$sha256[i]))
  if ("section" %in% names(rows)) stopifnot(all(file.exists(rows$section)),all(file.exists(rows$evidence)))
}
confirm("program",programs)
confirm("wording",reports)
confirm("render",subset(images,version=="earlier"))
remaining <- subset(versions,kind=="changed")
paths <- file.path(out,"iterations/history/earlier_snp",
                   sub("^reviews/opus_audit/snp_blocks/verify/","",remaining$source))
digests <- vapply(paths,function(path) digest::digest(file=path,algo="sha256"),character(1))
stopifnot(all(digests==remaining$sha256),all(file.exists(file.path("..",versions$source))))
print(table(versions$kind))
cat(nrow(versions),"earlier records in",length(unique(versions$source)),"paths\n")
