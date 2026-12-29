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
out <- "29_reagents/tables"
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
review <- file.path(work, "scratch/synthesis_mechanism")
directories <- c(polycomb = reference, shared = "../literature", review = review)
logs <- "../investigations/polycomb/logs"
read_text_table <- function(path, header = TRUE) {
  as.data.table(read.delim(path, header = header, colClasses = "character",
                           check.names = FALSE, na.strings = c("NA", ""), quote = "\"",
                           fileEncoding = "UTF-8"))
}
fresh <- function(name) read_text_table(file.path(out, paste0(name, ".tsv")))
sha <- function(path) digest::digest(file = path, algo = "sha256")

pairs <- new("identifier_changes.tsv")
sizes <- new("reviewed_sizes.tsv")
listed <- read_text_table("../literature/promoters.tsv")
valley <- read_text_table("../literature/reciprocal.tsv")
other <- read_text_table(file.path(review, "newlinks.tsv"))
promoter_log <- readLines("../logs/acq_reference_papers.log")
valley_log <- readLines(file.path(review, "newlinks.log"))
observed <- read_text_table("../reviews/synthesis_mechanism/sources.tsv")
stopifnot("10.1038/nature13199 PMC4127885 PMC public full text" %in% promoter_log,
          any(grepl("unresolved 10.1038/s13059-018-1390-8", valley_log, fixed = TRUE)),
          sum(startsWith(promoter_log, "10.")) == sizes[set == "promoters", retrieved],
          nrow(listed) == sizes[set == "promoters", retained],
          any(startsWith(valley_log, "RuntimeError: 8/9 papers retrieved")),
          nrow(other) == sizes[set == "newlinks", retained])
for (i in which(pairs$intended)) {
  tab <- if (pairs$set[i] == "newlinks") other else listed
  keep <- tab[requested == pairs$requested[i]]
  stopifnot(nrow(keep) == 1L, keep$pmcid == pairs$pmcid[i], keep$title == pairs$title[i],
            pairs$included[i])
}
correct <- pairs[set == "newlinks" & intended == TRUE]
stopifnot(correct$other_sets_with_doi >= 1L, sum(valley$pmcid == correct$pmcid, na.rm = TRUE) == 1L,
          sum(observed$pmcid == correct$pmcid, na.rm = TRUE) == 1L,
          valley[pmcid == correct$pmcid, doi] == correct$doi,
          observed[pmcid == correct$pmcid, doi] == correct$doi,
          correct$cited_in_mechanism, !pairs[requested == "10.1038/nature13199", included])
print(pairs[, .(requested, included, other_sets_with_doi, cited_in_mechanism)])
print(sizes)
