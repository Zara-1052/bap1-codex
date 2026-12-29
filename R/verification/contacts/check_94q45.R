# Rscript verification/contacts/check_94q45.R
# Compare every keyed assessment with the original written source,
# including the earlier link and version checks that predate 94q01.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
folder <- "94_claims/tables/first"
latest <- function(name) as.data.table(read.delim(file.path(folder,paste0(name,".tsv")),
      quote = '"', colClasses = "character", na.strings = character()))
early <- readLines("../reviews/opus_factcheck/README.md")
review <- readLines("../reviews/opus_freshread/README.md")
checks <- list()
documents <- latest("document_versions")
first <- documents[step == "first"]
reader <- documents[step == "reader" & file == "OPUS_REPORT.md"]
added <- documents[step == "added_pair" & file == "OPUS_REPORT.md"]
stopifnot(all(vapply(substr(first$md5,1,12),function(hash) any(grepl(hash,early,fixed=TRUE)),TRUE)),
          any(grepl(reader$md5,review,fixed=TRUE)),any(grepl(substr(added$md5,1,8),review,fixed=TRUE)),
          as.integer(reader$bytes) == 20121L, nrow(documents) == 12L)
# Compare the precise one-line edit against the repository diff and
# the revised statement about the double-positive class.
change <- latest("new_pair_contrast")
difference <- git_read(c("diff","--no-ext-diff","-U0",original_version("31b01a2"),original_version("7fc691a"),
                   "--","OPUS_REPORT.md"))
stopifnot(any(difference == paste0("-",change$before)),any(difference == paste0("+",change$after)),
         change$line == 28L, grepl("+1.14",change$after,fixed=TRUE))
# The sentence about uncommitted output needs a version qualification.
# Compare exactly what each of the three archived assay tables held.
study <- "investigations/ub_composition/other_assays"
releases <- rbindlist(lapply(c("271bc46","31b01a2","9f8c747"),function(prefix) {
    tree <- git_read(c("ls-tree","--name-only","-r",original_version(prefix),"--",study))
    file <- file.path(study,"results/key_numbers.tsv")
    numbers <- as.data.table(archive_table(prefix,file))
    data.table(prefix, README = file.path(study,"README.md") %in% tree, rows = nrow(numbers),
      adult_me3 = sum(numbers$assay == "H3K27me3_adult"),
      adjusted_Hox = numbers[assay == "RING1B_adult" & route == "pairs" & quantity == "adj_hox",mean],
      adjusted_up = numbers[assay == "RING1B_adult" & route == "pairs" & quantity == "adj_ov_up",mean])
}))
write_precise(releases,"verification/contacts/94q45_assays.tsv")
stopifnot(identical(releases$rows,c(93L,208L,208L)), identical(releases$adult_me3,c(0L,31L,31L)),
          !releases$README[1], all(releases$README[-1]), uniqueN(releases$adjusted_up) == 1,
          uniqueN(releases$adjusted_Hox) == 1)

tab <- latest("first_checklist")
stopifnot(identical(tab$id,c(as.character(1:38),paste0(38,letters[1:4]),as.character(39:55))))
lines <- apply(tab[, .(id,location,claim,basis,verdict)],1,paste,collapse=" | ")
checks$early <- check_columns(data.frame(line = as.integer(tab$line), text = paste0("| ",lines," |")),
  data.frame(line = 61:119, text = early[61:119]), "all earlier assessment rows", "line")
concerns <- latest("reader_questions")
stopifnot(identical(concerns$id,as.character(1:30)),
     identical(as.logical(concerns$starred),grepl("★",review[as.integer(concerns$line)],fixed=TRUE)))
suggestions <- latest("reader_suggestions")
selected <- as.integer(unlist(strsplit(suggestions$proposed_lines,",")))
required <- grep("^>",review)
required <- required[required >= 129 & required < 205 & !startsWith(review[required],"> Current")]
checks$quotes <- check_columns(data.frame(line = selected), data.frame(line = required),
                    "all suggested text lines","line")
frozen <- archive_lines("9f8c747","OPUS_REPORT.md")
for (i in seq_len(nrow(suggestions))) {
    d <- suggestions[i]
    a <- as.integer(d$first_revised)
    b <- as.integer(d$last_revised)
    stopifnot(identical(d$revised,paste(trimws(frozen[a:b]),collapse=" ")))
}
# The 12:25 snapshot differs from the contemporaneous working tree
# for exactly two references to the same not-yet-added README.
links <- latest("early_links")
stopifnot(nrow(links) == 46L, sum(links$file == "OPUS_REPORT.md") == 12L,
          identical(links[status != "ok",line],c("16","89")), all(links$present_by_1307 == "TRUE"),
          all(links[status != "ok",target] == "other_assays/README.md"),
          nrow(links[grepl("#",target,fixed=TRUE)]) == 1L)
current <- latest("four_file_links")
previous <- fread("verification/contacts/94q41/links.tsv",header=FALSE,col.names=c("status","file","target"))
previous[, `:=`(line = sub("^.*:", "",file), file = sub(":[0-9]+$","",sub("^/data2/codex/research/","",file)))]
checks$partial <- check_columns(current,previous,"all early four-file targets")
write_comparisons(checks,"94q45.tsv")
