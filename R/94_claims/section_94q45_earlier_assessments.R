# 94_claims/section_94q45_earlier_assessments.R
# Which sources and which version of the report did the earliest readers see?
# Unit    One assessment, proposed change, or line of the report
# Inputs  Archived documents at 271bc46, 31b01a2, 7fc691a and the 9f8c747 freeze
# Outputs 94_claims/tables/first/ with source versions, questions, suggestions and archived links
# From research/R with original Git objects run   Rscript 94_claims/section_94q45_earlier_assessments.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/publication_links.R")
out <- "94_claims/tables/first"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
versions <- c(first = "271bc46", reader = "31b01a2", added_pair = "7fc691a", frozen = "9f8c747")
report <- "OPUS_REPORT.md"
guide <- "investigations/ub_composition/README.md"
handoff <- "OPUS_HANDOFF.md"
coverage <- "investigations/ub_composition/REPRODUCE.md"
first <- archive_lines(versions["reader"], "reviews/opus_factcheck/README.md")
second <- archive_lines(versions["frozen"], "reviews/opus_freshread/README.md")

# 94q45.1  Resolve report revisions, including the change within the second review
# A single change to the H3K27me3 paragraph introduced the active-site
# comparison of +1.14 versus +0.48. Identify the exact two wordings.
dates <- bind_rows(lapply(names(versions),function(step) {
  prefix <- versions[[step]]
  files <- c(report, guide, handoff)
  paths <- vapply(files,function(path) archive_copy(prefix,path),"")
  data.frame(step, prefix, file = files, bytes = unname(file.size(paths)),
             md5 = unname(tools::md5sum(paths)), when = git_read(c("show","-s","--format=%cI",original_version(prefix))))
}))
print(dates[dates$file == report, ])
before <- archive_lines(versions["reader"],report)
after <- archive_lines(versions["added_pair"],report)
stopifnot(length(before) == length(after))
line <- which(before != after)
change <- data.frame(line, before = before[line], after = after[line])
print(change)
write_review(dates,file.path(out,"document_versions.tsv"))
write_review(change,file.path(out,"new_pair_contrast.tsv"))

# 94q45.2  The first list included four supplemental items after item 38
# Use the label, including its suffix. Treat the wording as a historical
# assessment. Direct checks of individual measurements are in 94q42–44.
rows <- grep("^[|] [0-9]+[a-z]? [|]", first)
values <- strsplit(sub(" [|]$", "", substring(first[rows],3)), " | ", fixed = TRUE)
stopifnot(all(lengths(values) == 5L))
table <- as.data.frame(do.call(rbind,values),stringsAsFactors = FALSE)
names(table) <- c("id","location","claim","basis","verdict")
table$line <- rows
stopifnot(!anyDuplicated(table$id))
print(select(filter(table, startsWith(id,"38")),id,location,claim))
write_review(table,file.path(out,"first_checklist.tsv"))

# 94q45.3  Ten suggested changes address more than ten numbered comments
# One heading can include two replacements. A suggestion can address
# several concerns, and the later report can express it in other words.
location <- grep("^[0-9]+[.] ", second)
comments <- data.frame(id = as.integer(sub("[.].*$", "", second[location])),
                       line = location, starred = grepl("★",second[location],fixed = TRUE),
                       concern = sub("^[^*]*[*][*]","",second[location])) %>%
  filter(line > grep("^## 3[.]",second), line < grep("^## 4[.]",second)) %>%
  mutate(concern = sub("[*][*].*$","",concern))
print(count(comments,starred))
proposals <- grep("^[*][*][0-9]+[.] ",second)
recommendations <- grep("^> Replacement:",second)
which_item <- findInterval(recommendations, proposals)
# Each entry below points to the *revised* passages. These links are
# an editorial comparison, not an automatic acceptance of each proposal.
observed <- list(10:13,17:19,23:27,28L,30:44,141:145,45:60,62:63,65:69,126:130)
associated <- list(1L,2L,c(12L,13L),14L,c(15L,17L),30L,c(18L,19L),21L,c(22L,23L),10L)
stopifnot(setequal(unlist(associated), comments$id[comments$starred]),
          length(proposals) == length(associated))
frozen <- archive_lines(versions["frozen"],report)
sections <- bind_rows(lapply(seq_along(proposals),function(i) {
   selected <- recommendations[which_item == i]
   quoted <- unlist(lapply(selected, function(line) {
      end <- line
      while (end < length(second) && startsWith(second[end + 1L], ">")) end <- end + 1L
      line:end
   }))
   data.frame(item = i, source_line = proposals[i],
      comments = paste(associated[[i]],collapse=","),
      proposed_lines = paste(quoted,collapse=","),
      first_revised = min(observed[[i]]), last_revised = max(observed[[i]]),
      proposed = paste(sub("^> *(Replacement: )?", "",second[quoted]),collapse=" "),
      revised = paste(trimws(frozen[observed[[i]]]), collapse=" "))
}))
print(select(sections,item,comments,proposed_lines,first_revised,last_revised))
write_review(comments,file.path(out,"reader_questions.tsv"))
write_review(sections,file.path(out,"reader_suggestions.tsv"))

# 94q45.4  Could a reader follow each citation at the time?
# The 12:25 review counted two links to an assay README that was
# available in the working tree but absent from that commit. Keep
# both the archived and next-commit status. The later list includes
# the reproduction guide and treats local anchors independently.
link_patterns["early"] <- link_patterns["reviewer"]
initial_links <- check_documents(versions["first"],"early",c(report,guide,handoff)) %>%
    filter(status != "external")
later_tree <- git_read(c("ls-tree","-r","-t","--name-only",original_version(versions["reader"])))
initial_links$present_by_1307 <- mapply(function(file, target) {
  relative_target(file,sub("#.*$","",target)) %in% later_tree
},initial_links$file,initial_links$target)
partial_links <- check_documents(versions["frozen"],"early",c(report,handoff,guide,coverage)) %>%
    filter(status != "external")
print(count(initial_links,file,status,present_by_1307))
print(count(partial_links,file,status))
write_review(initial_links,file.path(out,"early_links.tsv"))
write_review(partial_links,file.path(out,"four_file_links.tsv"))
cat("Saved the earlier published evidence in",out,"\n")
