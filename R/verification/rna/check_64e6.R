# From research/R in mariner_env run   Rscript verification/rna/check_64e6.R
# The first Python source revision is unavailable. The assertion,
# corrected selector, current folder, and numerical outcome survive.
base <- "../reviews/opus_audit/atac_counts"
logs <- file.path(base,"logs")
failure <- readLines(file.path(logs,"consensus_rules_attempt1_failed.log"))
stopifnot(any(grepl("assert c2.exists() and len(ctrl) == 5 and len(mut) == 6",failure,fixed = TRUE)),
          any(failure == "AssertionError"))
files <- read.delim("64_atac/historical/matching_names.tsv",quote = "")
reported <- read.delim("64_atac/historical/containment_by_input.tsv")
key <- read.delim("64_atac/tables/input_paths.tsv")
lookup <- names(table(files$library))
expected <- sub("^ATAC","",key$library[key$at_sheet_path])
stopifnot(identical(as.logical(files$appledouble),as.logical(files$sidecar)),
          setequal(lookup,expected),all(table(files$library,files$sidecar) == 1L),
          all(files$bytes[files$sidecar] == 4096),!anyDuplicated(files$name))
check <- table(files$group,files$sidecar)
print(check)
stopifnot(identical(as.integer(rowSums(check)),c(10L,12L)),
          identical(as.integer(check[,"FALSE"]),c(5L,6L)))
lines <- tail(readLines(file.path(logs,"consensus_ctr2_check.log")),2L)
messages <- with(reported,sprintf("%d files (%s Ctr2): %d / %d",inputs,ifelse(has_ctrl2,"with rebuilt","no"),
                               contained,tested))
print(messages)
stopifnot(identical(messages,lines))
cat("Both archived containment totals and all eleven file identities agree.\n")
