# Rscript verification/contacts/check_94q46.R
# Archive-only chronology of historical reviews. Do not contact anyone
# or repeat any earlier commands. IDs count documented records, not
# independently observed launches or confirmation of private activity.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
out <- "verification/contacts/94q46"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
save <- function(x, name) write_precise(x, file.path(out,paste0(name,".tsv")))
report <- "OPUS_REPORT.md"
root <- "reviews/opus_audit"
handoff <- "OPUS_HANDOFF.md"
advice <- "reviews/opus_fable/README.md"
register <- file.path(root,"README.md")
summary <- file.path(root,"SUMMARY.md")
hypotheses <- "memory/hypotheses.md"
checks <- list()
minutes <- function(clock) {
  stopifnot(all(grepl("^[0-9][0-9]:[0-9][0-9]$",clock)))
  as.integer(substr(clock,1,2))*60 + as.integer(substr(clock,4,5))
}
extract <- function(lines, pattern) unlist(regmatches(lines,gregexpr(pattern,lines,perl=TRUE)),
                            use.names=FALSE)

# The first claim about 67 insertions omitted the manifests.
# Count changes separately at the pre-review, frozen, final review,
# and closing revisions. Restrict output to file names and counts.
origin <- original_version("d125803")
versions <- c("271bc46","9f8c747","f162843","7de1ab3","698e871","83d1b12")
changes <- rbindlist(lapply(versions,function(id) {
  held <- original_version(id)
  files <- c("README.md","literature/README.md","STATUS.md","CONTINUATION.md",
             "FINDINGS.md","MEMORY.md","memory/","manifests/")
  differences <- git_read(c("diff","--no-ext-diff","--numstat",origin,held,"--",files))
  d <- fread(text=paste(differences,collapse="\n"),sep="\t",header=FALSE,
       col.names=c("added","removed","path"))
  extra <- git_read(c("diff","--no-ext-diff","--name-only","--diff-filter=A",origin,held,"--",files))
  d[, `:=`(prefix=id,new=path %in% extra)]
}))
save(changes,"changed_files")
fixed <- c("STATUS.md","CONTINUATION.md","FINDINGS.md","memory/MEMORY.md")
unchanged <- rbindlist(lapply(versions,function(version) {
  tree <- git_read(c("ls-tree","-r",origin,"--",fixed))
  current <- git_read(c("ls-tree","-r",original_version(version),"--",fixed))
  stopifnot(identical(tree,current),length(tree)==length(fixed))
  data.table(prefix=version,path=fixed,present=fixed %in% sub(".*\t","",tree),
             same_object=fixed %in% sub(".*\t","",current))
}))
save(unchanged,"stable_documents")
checks$diff <- check_columns(changes[prefix == "f162843"],
   data.table(path=c("README.md","literature/README.md","manifests/inputs.tsv",
        "manifests/retained_files.tsv","memory/hypotheses.md","memory/opus_instructions.md",
        "memory/pi_notes.md"), added=c(2,2,10,4,162,17,33), removed=0L, new=c(rep(FALSE,5),TRUE,TRUE)),
   "final review edits to standing material","path")
stopifnot(changes[prefix=="271bc46" & !startsWith(path,"manifests/"),sum(added)] == 67L,
          changes[prefix=="271bc46",sum(added)] == 75L)

# Preserve the distinction between initial hypotheses, subsequent tests
# and revisions. Recording before calculating an additional result does
# not make it independent of earlier observations that suggested it.
text <- archive_lines("9f8c747",hypotheses)
questions <- grep("^## O[1-5][.]",text)
opening <- questions + 2L
timing <- data.table(id=sub("^## (O[1-5]).*$","\\1",text[questions]), heading=questions,
         written=extract(text[opening],"[0-9]{2}:[0-9]{2}(?= UTC)"),
         relative_to_own_result=ifelse(grepl("before",text[opening]),"before","after prior observation"),
         origin=c("initial","initial","after viewing O1","follow-up to O1","follow-up to O1"))
stopifnot(identical(timing$written,c("10:01","10:17","10:55","13:47","14:25")))
guide <- archive_lines("9f8c747","investigations/ub_composition/REPRODUCE.md")
timing[,named_in_title:=id %in% c("O1","O2","O3")]
stopifnot(any(grepl("O1–O3",guide,fixed=TRUE)),any(grepl("(O4)",guide,fixed=TRUE)),any(grepl("(O5)",guide,fixed=TRUE)))
save(timing,"hypotheses")

# Text evidence only. Do not archive private messages or contact logs.
# Read the numbered consultation entries at each release. A 10-line
# reading advice list has no bearing on the 14 starred concerns.
checksums <- rbindlist(lapply(versions,function(prefix) {
  tree <- git_read(c("ls-tree","--name-only",original_version(prefix),"--",advice))
  if (!length(tree)) return(data.table(prefix,recorded=NA_integer_,last_line=NA_integer_))
  doc <- archive_lines(prefix,advice)
  hits <- grep("^[|] [0-9]+ [|]",doc)
  labels <- as.integer(sub("^[|] ([0-9]+) .*","\\1",doc[hits]))
  stopifnot(identical(labels,seq_along(labels)))
  data.table(prefix,recorded=length(labels),last_line=tail(hits,1))
}))
save(checksums,"advice_rows")
checks$advice <- check_columns(checksums[prefix %in% c("9f8c747","f162843","83d1b12")],
  data.table(prefix=c("9f8c747","f162843","83d1b12"),recorded=c(8L,10L,13L)),
  "recorded consultation counts","prefix","recorded")
history <- archive_lines("37c62a1",handoff)
freeze <- archive_lines("9f8c747",report)
stopifnot(any(grepl("09:54 UTC",history,fixed=TRUE)),
          any(grepl("consulted seven times",freeze,fixed=TRUE)),
          any(grepl("16 turns",history,fixed=TRUE)))
records <- fread("94_claims/tables/records/review_folders.tsv")
stopifnot(nrow(records) == 10L, "literature/opus_novelty.md" %in%
    git_read(c("ls-tree","--name-only",original_version("37c62a1"),"--","literature/opus_novelty.md")))
# Establish what each note itself discloses. Do not claim to have
# inspected system activity or the original queries in a remote service.
novelty <- archive_lines("37c62a1","literature/opus_novelty.md")
queries <- grep("^[0-9]+[.] ",novelty)
named <- which(grepl("Ferguson",novelty[queries]) | grepl("UC San Diego",novelty[queries],fixed=TRUE))
stopifnot(identical(named,c(4L,5L)))
saved_receipts <- data.table(measurement=c("documented start time","earlier output directories",
     "separate reading note","identified web query numbers","non-primary model turns in the handoff",
     "spike interruption","assay interruption","FASTQ directory timestamp"),
     value=c("09:54",nrow(records),"1",paste(named,collapse=","),"16","10:19","13:00","20:01:35"),
     evidence=c(handoff,"94_claims/tables/records/review_folders.tsv","literature/opus_novelty.md",
       "literature/opus_novelty.md",handoff,"investigations/ub_composition/spike/README.md",
       "investigations/ub_composition/other_assays/README.md",
       "reviews/opus_audit/genotype_sweep_chromatin/verify/README.md"))
for (i in 6:8) {
  lines <- archive_lines("83d1b12",saved_receipts$evidence[i])
  stopifnot(any(grepl(saved_receipts$value[i],lines,fixed=TRUE)))
}
save(saved_receipts,"record_evidence")

# The two early claims share a recording time, not a withdrawal time.
# The 19:35 RING1B statement is documented in a handoff, not a raw message.
opened <- archive_lines("d92605b",register)
revised <- archive_lines("f162843",register)
stopifnot(all(c("S1","S2") %in% sub("^[|] (S[12]) .*$","\\1",grep("^[|] S[12] [|]",opened,value=TRUE))),
          any(grepl("16:18",opened,fixed=TRUE)),any(grepl("19:35",history,fixed=TRUE)))
times <- data.table(id=c("S1","S2"),topic=c("Ctrl3","RING1B"), recorded="16:18",reported=c(NA,"19:35"),
    closed=extract(grep("^[|] S[12] [|]",revised,value=TRUE),"(?<=Closed )19:30|(?<=Withdrawn )19:58"))
times[,elapsed_from_record:=minutes(closed)-minutes(recorded)]
times[!is.na(reported),elapsed_from_report:=minutes(closed)-minutes(reported)]
save(times,"withdrawal_timing")
checks$timing <- check_columns(times, data.table(id=c("S1","S2"),elapsed_from_record=c(192,220),
    elapsed_from_report=c(NA,23)), "minutes between recorded interpretations", "id",
    c("elapsed_from_record","elapsed_from_report"))

# A file at the time of the final check could still be a draft.
# Use the archive dates and visible status separately. The three
# purportedly pending reports have a completed version before 22:08.
phases <- c("f00e3b7","0de7162","567546c","f29e5be","f162843","7de1ab3","698e871","83d1b12")
unit_files <- function(prefix) {
  tree <- git_read(c("ls-tree","-r","--name-only",original_version(prefix),"--",root))
  units <- grep("/verify/README[.]md$",tree,value=TRUE)
  unit <- sub("/verify/README.md$","",sub("^reviews/opus_audit/","",units))
  alignment <- "align_filters" %in% unit
  draft <- if (alignment) !any(grepl("Work ran",archive_lines(prefix,
      file.path(root,"align_filters/verify/README.md")),fixed=TRUE)) else FALSE
  data.table(prefix,unit,present=TRUE,draft_alignment=unit=="align_filters" & draft)
}
roster <- rbindlist(lapply(phases,unit_files))
save(roster,"review_roster")
amounts <- roster[,.(files = .N, alignment_drafts = sum(draft_alignment)),by=prefix]
save(amounts,"review_counts")
checks$roster <- check_columns(amounts,data.table(prefix=phases,files=c(33,35,36,37,38,38,38,38),
     alignment_drafts=c(0,0,0,0,1,0,0,0)), "review files by commit","prefix")
needed <- c("gst_young","gst_runs","genotype_sweep_dna_hic_rna","align_filters")
publication <- rbindlist(lapply(needed,function(unit) {
   path <- file.path(root,unit,"verify/README.md")
   revisions <- git_read(c("log","--format=%cI",original_version("7de1ab3"),"--",path))
   header <- archive_lines("7de1ab3",path)
   clock <- extract(head(header,6),"[0-9]{2}:[0-9]{2}")
   data.table(unit,first_commit=tail(revisions,1), latest_commit=revisions[1],
      narrative_start=clock[1],narrative_end=clock[2])
}))
publication[,available_at_2208:=latest_commit <= "2026-12-19T22:08:25+00:00"]
save(publication,"review_times")
stopifnot(sum(publication$available_at_2208) == 3L,
          any(grepl("21:xx",archive_lines("f162843",summary),fixed=TRUE)),
          any(grepl("about 22:45",archive_lines("698e871",summary),fixed=TRUE)))

# A record of six workflows before the last check is not an exact count
# of people or processes. Only seven of wave four's units were named
# together. Fifteen is a difference of counts rather than a full roster.
wave <- grep("^- [*][*]Wave [1-3][*][*]",revised,value=TRUE)
units <- lapply(wave,function(s) sub("/$","",extract(s,"(?<=`)[a-z0-9_]+/(?=`)")))
ids <- unique(unlist(lapply(c("66f9a0f","f0fd1ed","e5fa0e6"),function(p)
     extract(archive_lines(p,handoff),"wf_[a-f0-9]+-[a-f0-9]+"))))
stopifnot(length(ids)==7L, all(unlist(units) %in% roster[prefix == "7de1ab3",unit]),
          identical(lengths(units),c(14L,3L,4L)))
original_folders <- fread("verification/contacts/94q41/folders.tsv")
for (branch in unique(original_folders$root))
  stopifnot(setequal(original_folders[root==branch,entry],units[[1]]))
n <- roster[prefix=="7de1ab3",.N]
counts <- data.table(first_wave=length(units[[1]]),second_wave=length(units[[2]]),
  third_wave=length(units[[3]]),fourth_inferred=n-2-sum(lengths(units)),
  corrections=2L, verified_folders=n, nominal_tasks_if_two_per_folder=2L*n,
  named_workflows=length(ids)-1L,with_final_review=length(ids),
  partial_folders=uniqueN(original_folders$entry))
save(counts,"workflow_totals")
write_comparisons(checks,"94q46.tsv")
