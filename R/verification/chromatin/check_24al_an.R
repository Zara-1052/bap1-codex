# The saved search and line-validation results predate later file
# additions and script edits. Verify all retained versions separately.
library(data.table)
source("verification/chromatin/compare_printed.R")
source("shared/decimal_input.R")
source("shared/precision.R")
out <- "24_consumers/tables"
origin <- "../reviews/opus_audit/offset_consumers"
ref <- file.path(origin,"results")
proof <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
read_result <- function(folder,name,chars=character()) {
  table <- fread(file.path(folder,name),na.strings=c("NA",""),integer64="double",
                 colClasses=if (length(chars)) list(character=chars) else NULL)
  for (k in names(table)[vapply(table,is.character,TRUE)])
    set(table,i=which(table[[k]]==""),j=k,value=NA_character_)
  table
}

a <- as.data.table(read.delim(file.path(out,"consumers.tsv"),sep="\t",quote='"',na.strings=c("","NA")))
b <- as.data.table(read.delim(file.path(origin,"consumers.tsv"),sep="\t",quote='"',na.strings=c("","NA")))
compare_tables("24al_manual",a,b,"id")
old <- read_result(file.path(out,"historical"),"dispositions.tsv")
compare_tables("24al_dispositions",old,read_result(ref,"dispositions.tsv"),"file")
updated <- read_result(out,"dispositions.tsv")
preserved <- old[disposition!="missing_now"]
compare_tables("24al_unchanged",updated[file %in% preserved$file],preserved,"file")
new <- updated[!preserved,on="file"]
stopifnot(nrow(new)==3L,all(grepl(" ",new$file)),all(file.exists(new$file)),
          all(new$disposition=="reads_lab_tracks_unlisted"))
print(new)
lines <- read_result(out,"resolved_lines.tsv")
stopifnot(nrow(lines)==73L,sum(lines$found)==67L,all(lines$matches_now))
print(lines[found==FALSE,.(id,line,current_line)])
original <- readLines(file.path(origin,"verify/logs/v8_provenance.log"),warn=FALSE)
# Check the 8 targeted code blocks at the locations of the same text.
spots <- c("C09","C24","C23","C21","C30","C49","C51","C58")
ranges <- list(172:178,165:171,170:182,133:134,45:49,146:148,67:70,42:44)
check_source <- rbindlist(lapply(seq_along(spots),function(i) {
  id <- spots[i]
  at <- match(paste("--",id),original)
  snippet <- original[at+seq_along(ranges[[i]])]
  source <- readLines(lines$current[match(id,lines$id)],warn=FALSE)
  check <- sapply(ranges[[i]]+0L,function(n)source[n])
  candidate <- which(source==snippet[1L])
  starts <- candidate[vapply(candidate,function(k)
             identical(unname(source[k+seq_along(snippet)-1L]),snippet),logical(1L))]
  data.table(id=id,archived_start=ranges[[i]][1L],at_old_line=all(check==snippet),
             matching_starts=paste(starts,collapse=","),present=length(starts)>0L)
}))
print(check_source)
fwrite(check_source,"verification/chromatin/24an_blocks.tsv",sep="\t")
# Locate references from the earlier paper tree, the rerun, and the
# marker mentions. Keep exact documentation differences in a table.
path <- file.path(out,"search")
current <- readLines(file.path(path,"tad_readers.txt"))
past <- grep("^/data2/rs_256/hic/cool/paper/",original[1:13],value=TRUE)
compare <- data.table(file=union(past,current))
compare[,`:=`(then=file %in% past,now=file %in% current)]
print(compare[then!=now])
fwrite(compare,"verification/chromatin/24an_tad_files.tsv",sep="\t")
mentions <- as.data.table(tsv_decimal(file.path(path,"escaper_mentions.tsv")))
previous <- sub("^   [.][.][.] ","",grep("^   [.][.][.] ",original,value=TRUE))
cat("Escaper context windows",length(previous),"archived,",nrow(mentions),"now,",
    sum(mentions$context %in% previous),"exact window matches\n")
uses <- readLines(file.path(path,"anchor_readers.txt"))
stopifnot(all(grepl("[.]md$",uses)))
cat("Anchor signal references",length(uses),"all in Markdown\n")
d <- read_result(path,"coverage.tsv")
print(d[,.(previous=sum(before),current=sum(now),both=sum(before & now),
           additions=sum(!before & now),lost=sum(before & !now)),by=search])
# A saved source list can contain entries absent from the recorded
# regular expression. Distinguish this from actual file removal.
missing <- d[before & !now]
missing[,path:=ifelse(search=="hic_paper_candidates",file.path("/data2/rs_256/hic/cool/paper",file),
                       file.path("/data2/codex",file))]
missing[,available:=file.exists(path)]
print(missing[, .N,by=.(search,available)])
fwrite(missing,"verification/chromatin/24am_not_recaptured.tsv",sep="\t")

