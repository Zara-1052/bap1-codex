# Rscript verification/chromatin/check_history.R from research/R
# All historical source versions, exact changes, present evidence and
# tested file versions in this group. Never execute an archived program.
source("verification/chromatin/compare_tables.R")
prefix <- "verification/chromatin"
history <- file.path(prefix,"history")
programs <- fread(file.path(history,"programs.tsv"))
review <- fread(file.path(prefix,"history_review.tsv"))
ledger <- fread(file.path(prefix,"coverage.tsv"))
catalog <- fread("verification/core/history/program_history.tsv")
inputs <- fread(file.path(history,"receipts.tsv"))
within_group <- paste0("^investigations/(temporal_order|ub_composition|fragments|asymmetry)/",
                      "|^code/opus/bam_fragments[.]py$|^reviews/opus_audit/norm_compare/")
target <- catalog[grepl(within_group,example_path) & (is.na(same_bytes_now) | same_bytes_now=="")]
stopifnot(nrow(target)==32L,uniqueN(target$object)==nrow(target),!anyDuplicated(review$object),
          !anyDuplicated(programs$object),setequal(target$object,review$object),
          setequal(programs$object,review$object),all(nzchar(review$difference)),
          all(file.exists(review$section)),all(file.exists(review$evidence)))
joined <- merge(programs,review,by=c("object","source"),all=TRUE)
stopifnot(nrow(joined)==nrow(target),all(file.exists(file.path(history,joined$diff))),
          all(joined$source %in% ledger$source))
compare_tables("program_identity",joined[,.(object,source,old_sha256,old_bytes)],
               target[,.(object,source=example_path,old_sha256=sha256,old_bytes=bytes)],
               c("object","source"),directory=history)
hash <- function(file) digest::digest(file=file,algo="sha256")
stopifnot(all(vapply(file.path("..",joined$source),hash,"")==joined$current_sha256))
stopifnot(all(vapply(file.path(history,inputs$copy),hash,"")==inputs$sha256))
stopifnot(all(vapply(review$evidence,function(file) any(readLines(file,warn=FALSE)=="status=0"),TRUE)))

# The retained call to the normalization regression changed only the
# file name (date to first pair). Test the old table against today's copy.
Sys.setenv(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_TERMINAL_PROMPT="0")
git <- function(...) system2("git",c("--no-pager","--no-optional-locks","-C","..",...),stdout=TRUE)
study <- "reviews/opus_audit/norm_compare/verify/results"
old <- file.path(study,"n6_pm1_2023-09-27.tsv")
visible <- file.path("..",study,"n6_pm1_first_pair.tsv")
row <- strsplit(git("ls-tree","0c8b7395","--",old),"[[:space:]]+")[[1L]]
stopifnot(row[2]=="blob",row[4]==old)
raw <- charToRaw(paste0(paste(git("cat-file","blob",row[3]),collapse="\n"),"\n"))
stopifnot(digest::digest(raw,algo="sha256",serialize=FALSE)==hash(visible))
compare_tables("first_date",fread("24_normalization/tables/independent/n6_pm1_first_pair.tsv"),
               fread(text=rawToChar(raw)),c("d_mut","d_ctrl"),"S",atol=1e-12,directory=history)

# Log the check associated with each source, including historical limits.
# Exact source recovery is separate from certainty that the source ran.
fwrite(joined,file.path(history,"source_evidence.tsv"),sep="\t")
print(joined[,.N,by=status])
cat(nrow(joined),"historical programs at",uniqueN(joined$source),"paths and",
    nrow(inputs),"retained real-data files accounted for\n")
