# Rscript verification/contacts/check_94q47.R
# Bind the manually reviewed links to the four historical sets by ID.
# Check all 280 records and retain the distinction between historical
# judgment, evidence type and what the linked R calculation establishes.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
out <- "verification/contacts/94q47"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
chapter <- "94_claims/tables"
read_sheet <- function(name) as.data.table(read.delim(file.path(chapter,paste0(name,".tsv")),
       colClasses="character", quote='"', comment.char="", na.strings=character()))
routes <- fread("verification/contacts/94q47_paths.tsv",quote="",na.strings=NULL)
checks <- list()

# First check the small group of contextual citations not covered
# by numerical effect tables. Keep the precise version and line number.
position <- function(file,prefix,line,phrase) {
  lines <- if (prefix=="local") readLines(file, warn=FALSE) else archive_lines(prefix,file)
  data.table(file,prefix,line,phrase,present=grepl(phrase,lines[line],fixed=TRUE))
}
study <- "investigations/ub_composition"
draft <- "/data2/codex/repos/astra-sources/research/bap1-paper.md"
context <- rbind(
 position(draft,"local",130,"subtle increase in Ring1B"),
 position(draft,"local",130,"Figure S2E"),
 position("investigations/regulatory_dna/README.md","9f8c747",6,"without established causal order"),
 position("OPUS_REPORT.md","271bc46",86,"without causal order"),
 position("OPUS_REPORT.md","9f8c747",175,"without established causal order"),
 position("OPUS_REPORT.md","9f8c747",176,"probably secondary"),
 position("OPUS_REPORT.md","9f8c747",177,"§26 TET comparison"),
 position("reviews/final/README.md","9f8c747",16,"Hi-C Figures 1C and 2E"),
 position("reviews/final/README.md","9f8c747",53,"§74"),
 position("reviews/final/README.md","9f8c747",23,"Tet"),
 position("memory/hypotheses.md","9f8c747",253,"binomial"),
 position("OPUS_REPORT.md","9f8c747",206,"withdrew two supporting arguments"),
 position("memory/hypotheses.md","9f8c747",614,"Withdrawn"),
 position("memory/hypotheses.md","9f8c747",631,"withdrawn"),
 position("memory/hypotheses.md","9f8c747",633,"an IgG control"),
 position(file.path(study,"lab_trace/README.md"),"9f8c747",308,"moves as a block"),
 position(file.path(study,"lab_trace/README.md"),"9f8c747",309,"pervasive prediction failed"))
print(context[present==FALSE])
write_precise(context,file.path(out,"context.tsv"))
stopifnot(all(context$present))
observed <- fread("22_ubiquitin/tables/temporal/summit_zone_effects.tsv")[
   mark == "ub" & zone == "center" & len == "sub"]
prior <- as.data.table(archive_table("271bc46","investigations/temporal_order/results/summit_zone_effects.tsv"))[
   mark == "ub" & zone == "center" & len == "sub"]
checks$profile <- check_columns(observed,prior,"additional summit interval",c("mark","zone","len"),
       fields = c("n_dates","log2_mut_ctrl_mean","min","max"), exact = "n_dates", tolerance=1e-10)
write_precise(observed,file.path(out,"summit.tsv"))

early <- read_sheet("first/first_checklist")
reader <- read_sheet("first/reader_questions")
audit <- read_sheet("records/statements")
later <- read_sheet("final/recommendations")
registry <- rbind(
 early[,.(id=paste0("E",id),review="12:25 version", reference="reviews/opus_factcheck/README.md",
           item=line,claim,assessment=verdict)],
 reader[,.(id=paste0("A",id),review="13:07 and 13:16 versions",reference="reviews/opus_freshread/README.md",
           item=line,claim=concern,assessment=ifelse(starred=="TRUE","starred","reader observation"))],
 audit[,.(id=paste0("C",.I),review="16:15 freeze",reference="reviews/opus_audit/factcheck/code/build_factcheck.py",
           item=as.character(.I),claim=statement,assessment=status)],
 later[,.(id,review="closing review",reference="reviews/opus_audit/final_factcheck/verify/code/verdicts.py",
           item=verdict_row,claim=quote,assessment=verdict)])
keys <- registry$id
stopifnot(nrow(early)==59L,nrow(reader)==30L,nrow(audit)==121L,nrow(later)==70L,
          !anyDuplicated(keys),!anyDuplicated(routes$id))
missing <- setdiff(keys,routes$id)
extras <- setdiff(routes$id,keys)
if (length(c(missing,extras))) {
  print(list(missing=missing,extras=extras))
  stop("Review labels disagree")
}
combined <- merge(registry,routes,by="id",all=TRUE)
combined <- combined[match(keys,id)]
stopifnot(identical(combined$id,keys),all(nzchar(combined$interpretation)))
checks$ids <- check_columns(combined,registry,"review identities","id")
paths <- unique(unlist(combined[,.(section,measurement,comparison)]))
paths <- setdiff(paths,"verification/contacts/94q47.tsv")
missing <- paths[is.na(file.size(paths)) | file.size(paths) == 0]
if (length(missing)) {
  print(missing)
  stop("Missing evidence")
}
# Deep links are checked in both directions. A data-table comparison
# verifies a measurement. It cannot prove every inference in a sentence.
prior_tests <- setdiff(unique(combined$comparison),"verification/contacts/94q47.tsv")
for (file in prior_tests) {
  test <- fread(file)
  if (sum(test$failures) != 0L || nrow(test)==0L) stop("Review evidence needs attention in ",file)
}
print(combined[, .(records=.N, scripts=uniqueN(section),tables=uniqueN(measurement)),by=review])
write_precise(combined,"verification/contacts/94q47_claims.tsv")
write_comparisons(checks,"94q47.tsv")
