# 24_consumers/section_24al_inventory.R
# Which studies actually use the scale of a laboratory chromatin track?
# Unit is a manually documented use or one screened file. One program
# can have both invariant and scale-dependent uses.
# Inputs are the original issue list, source files and saved search results.
# Outputs are tables/consumers.tsv, classifications by path and changes
# to the list of screened files after preserving embedded spaces.
# Working directory is research/R
# Rscript 24_consumers/section_24al_inventory.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("24_consumers/readers.R")
review <- "../reviews/opus_audit/offset_consumers"
search <- file.path(review,"results/search")
out <- "24_consumers/tables"
historical <- file.path(out,"historical")
dir.create(historical,showWarnings=FALSE,recursive=TRUE)

# 24al.1  Check the source record behind each manual judgment ----
# The source embeds a list of specific claims and their file locations.
# Read its literals without executing the Python analysis. Keep the quoted
# historical judgments separate from the new numerical checks.
cases <- consumer_entries(file.path(review,"code/build_consumers.py"))
cases[,id:=sprintf("C%02d",.I)]
setcolorder(cases,"id")
locations <- rbindlist(lapply(seq_len(nrow(cases)),function(i) {
  x <- cases[i]
  text <- if (file.exists(x$file)) readLines(x$file,warn=FALSE) else character()
  hits <- grep(x$match_text,text,fixed=TRUE)
  data.table(id=x$id,file=x$file,line=x$line,match_text=x$match_text,
             found=x$line %in% hits,candidates=paste(head(hits,5L),collapse=","))
}))
print(locations[found==FALSE])
print(cases[, .N,by=classification])
write_precise(locations,file.path(out,"reader_lines.tsv"))
write_precise(cases[,!"match_text"],file.path(out,"consumers.tsv"))

# 24al.2  Recover the original denominator and a path-safe version ----
# Splitting on all whitespace can turn a filename with spaces into
# several absent paths. Keeping one line per path restores those files.
lists <- c("repo_candidates","candidate_files","astra_core_consumers","track_column_users")
saved <- setNames(lapply(lists,function(k) readLines(file.path(search,paste0(k,".txt")))),lists)
wrong <- lapply(saved,function(paths) unlist(strsplit(paths,"[[:space:]]+")))
old <- classify_files(screened_paths(wrong),cases$file)
current <- classify_files(screened_paths(saved),cases$file)
write_precise(old,file.path(historical,"dispositions.tsv"))
write_precise(current,file.path(out,"dispositions.tsv"))
absent <- old[!current,on="file"][,change:="removed_token"]
restored <- current[!old,on="file"][,change:="restored_filename"]
print(rbind(absent,restored))
write_precise(rbind(absent,restored),file.path(out,"path_correction.tsv"))

# Keep manual uses separate from the bulk file counts. The 73 manual
# entries do not all arise in the candidate lists used for this count.
n <- rbindlist(list(before=old,after=current),idcol="version")
census <- n[, .N,by=.(version,owner,disposition)]
print(census)
print(n[,.(files=.N,available=sum(disposition!="missing_now")),by=version])
write_precise(census,file.path(out,"reader_counts.tsv"))
not_listed <- current[disposition=="reads_lab_tracks_unlisted"]
not_listed[,folder:=sub("^/data2/codex/([^/]+/[^/]+/[^/]+)/.*","\\1",file)]
print(not_listed[, .N,by=folder][order(-N)])
cat("Saved screened readers in",out,"\n")

