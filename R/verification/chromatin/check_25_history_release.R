# Rscript verification/chromatin/check_25_history_release.R from research/R
# Re-enumerate the retained revisions corresponding to the Dec 19 audit.
# Only the recorded original object IDs and exact table comparisons can
# support the association. No checkout, index change or historical launch.
source("verification/chromatin/compare_tables.R")
root <- "../reviews/opus_audit/fix_rerun/verify"
checks <- file.path(root,"results")
out <- "verification/chromatin/history/check_release"
dir.create(out,showWarnings=FALSE)
Sys.setenv(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_TERMINAL_PROMPT="0")
before <- "15bc5c6e58eb253fecfc9e0dd83b6805ca1a1f9f"
after <- "0c8b7395e729c3b691e66149252a037242908983"
later <- "f62d9d4bf745cecc030bc5beb2a8268bf2b53c66"
git <- function(...) {
  values <- system2("git",c("--no-pager","--no-optional-locks","-C","..",...),stdout=TRUE)
  stopifnot(is.null(attr(values,"status")))
  values
}
tree <- function(commit) {
  lines <- git("ls-tree","-r","-l",commit,"--","code/opus","investigations")
  path <- sub("^[^\\t]+\\t","",lines,perl=TRUE)
  fields <- do.call(rbind,strsplit(sub("\\t.*$","",lines,perl=TRUE)," +"))
  stopifnot(!anyDuplicated(path),all(fields[,2]=="blob"))
  data.table(path,object=fields[,3],bytes=as.numeric(fields[,4]))
}
get_blob <- function(tab,name) {
  row <- tab[path==name]
  stopifnot(nrow(row)==1L,grepl("^[a-f0-9]{40}$",row$object))
  stream <- pipe(paste("git --no-pager --no-optional-locks -C .. cat-file blob",row$object),"rb")
  on.exit(close(stream))
  bytes <- readBin(stream,"raw",n=row$bytes+1L)
  stopifnot(length(bytes)==row$bytes)
  bytes
}
# The old check counted modified files and added .halfpair copies in
# this scope. Retain other additions too rather than assuming none.
original <- tree(before)
release <- tree(after)
amended <- tree(later)
stamp <- git("log","-1","--format=%ct",after)
stopifnot(identical(git("rev-parse",paste0(after,"^")),before),
          format(as.POSIXct(as.numeric(stamp),origin="1970-01-01",tz="UTC"),tz="UTC")=="2026-12-19 21:22:16")
revisions <- data.table(stage=c("parent","full pairs","revised figures"),object=c(before,after,later))
revisions[,utc:=vapply(object,function(x) {
  epoch <- git("log","-1","--format=%ct",x)
  format(as.POSIXct(as.numeric(epoch),origin="1970-01-01",tz="UTC"),tz="UTC")
},"")]
fwrite(revisions,file.path(out,"revisions.tsv"),sep="\t")

# 1. Compare each modified path and both exact object IDs ----
diff <- merge(original[,.(path,parent_blob=object)],release[,.(path,commit_blob=object)],by="path",all=TRUE)
diff <- diff[is.na(parent_blob) | is.na(commit_blob) | parent_blob!=commit_blob]
diff[,status:=fcase(is.na(parent_blob),"A",is.na(commit_blob),"D",default="M")]
fwrite(diff,file.path(out,"all_changes.tsv"),sep="\t")
print(diff[,.N,by=status])
prior <- fread(file.path(checks,"check4_superseded.tsv"),na.strings=c("","NA"))
x <- diff[status=="M"]
x[,superseded_path:=file.path(dirname(path),"superseded",paste0(basename(path),".halfpair"))]
x[,superseded_blob:=release$object[match(superseded_path,release$path)]]
x[,superseded_exists:=file.exists(file.path("..",superseded_path))]
x[,superseded_in_commit:=!is.na(superseded_blob)]
x[,superseded_equals_parent:=superseded_in_commit & superseded_blob==parent_blob]
x[,is_code:=endsWith(path,".py")]
x[,old_copy:=fcase(superseded_equals_parent,"superseded .halfpair",
                   is_code,"git history only (f3e434e^)",default="MISSING")]
compare_tables("overwritten",x,prior[,names(x),with=FALSE],"path",directory=out)
# Contemporary live hashes are recorded in the original audit. No new
# observation of that past working directory is possible or assumed.
stopifnot(all(prior$live_blob==prior$commit_blob),all(prior$live_equals_commit),
          sum(x$is_code)==4L,sum(x$superseded_equals_parent)==31L)
code <- fread("verification/chromatin/25_historical_code.tsv")
stopifnot(all(code$reconstructed_blob==original$object[match(code$path,original$path)]))
fwrite(x,file.path(out,"overwritten_paths.tsv"),sep="\t",na="NA")
new <- diff[status=="A" & grepl("/superseded/",path) & endsWith(path,".halfpair"),
            .(superseded=path,live=sub("[.]halfpair$","",sub("/superseded/","/",path)),copy_blob=commit_blob)]
new[,prior:=original$object[match(live,original$path)]]
new[,now:=release$object[match(live,release$path)]]
new[,live_changed_in_commit:=now!=prior]
new[,superseded_equals_parent_live:=copy_blob==prior]
added <- fread(file.path(checks,"check4_superseded_added.tsv"))
compare_tables("additional",new[,names(added),with=FALSE],added,"superseded",directory=out)
fwrite(new,file.path(out,"additional_paths.tsv"),sep="\t")
stopifnot(all(new$superseded_equals_parent_live))
print(diff[status=="A" & !path %in% new$superseded,path])

# 2. Compare the twelve recorded newer edits and eight new copies ----
in_scope <- function(x) x[grepl("^(code/opus|investigations/(temporal_order|ub_composition))/",path)]
next_version <- merge(in_scope(release),in_scope(amended),by="path",all=TRUE,suffixes=c("_first","_second"))
next_version <- next_version[is.na(object_first) | is.na(object_second) | object_first!=object_second]
lines <- readLines(file.path(checks,"changed_since_f3e434e.txt"))
edits <- grep("^investigations/",lines,value=TRUE)
add <- sub("^[?][?] ","",grep("^[?][?] ",lines,value=TRUE))
stopifnot(setequal(next_version[!is.na(object_first),path],edits),
          setequal(next_version[is.na(object_first),path],add))
fwrite(next_version,file.path(out,"subsequent.tsv"),sep="\t",na="NA")

# 3. Read all six products directly from the retained revision. Ignore
# only the PDF CreationDate line for the date-free comparison.
without_date <- function(bytes) {
  starts <- grepRaw("CreationDate",bytes,fixed=TRUE,all=TRUE)
  breaks <- which(bytes==as.raw(10))
  keep <- rep(TRUE,length(bytes))
  for (i in starts) {
    from <- max(c(0L,breaks[breaks<i]))+1L
    to <- min(c(length(bytes),breaks[breaks>i]))
    keep[from:to] <- FALSE
  }
  bytes[keep]
}
expected <- fread(file.path(checks,"check5_figures.tsv"),na.strings=c("","NA"))
drawings <- rbindlist(lapply(expected$file,function(file) {
  saved <- file.path(dirname(file),"superseded",basename(file))
  full <- get_blob(release,file)
  partial <- get_blob(release,paste0(saved,".halfpair"))
  later_copy <- get_blob(amended,paste0(saved,".preaudit"))
  live <- get_blob(amended,file)
  data.table(file=file,md5_f3e434e=digest::digest(full,algo="md5",serialize=FALSE),
             eq_halfpair=identical(full,partial),eq_preaudit=identical(full,later_copy),
             eq_live=identical(full,live),eq_halfpair_wo_CreationDate=if (endsWith(file,".pdf"))
             identical(without_date(full),without_date(partial)) else NA)
}))
compare_tables("drawings",drawings,expected,"file",directory=out)
fwrite(drawings,file.path(out,"six_products.tsv"),sep="\t")

# 4. Recheck exact line numbers and text with the original source
# rather than inferring hard-coded captions from the amended files.
lines <- readLines(file.path(root,"logs/check5_figures.log"))
sections <- grep("^== hard-coded numeric text",lines)
annotations <- list()
for (i in seq_along(sections)) {
  name <- sub(" .*","",sub("^== hard-coded numeric text in ","",lines[sections[i]]))
  tsv <- file.path("investigations/ub_composition",name)
  text <- strsplit(rawToChar(get_blob(release,tsv)),"\n",fixed=TRUE)[[1]]
  selected <- grep("set_title|[.]text[(]|label=|fig[.]text",text)
  selected <- selected[grepl("[0-9]",sub("^[^(]*[(]","",text[selected]))]
  reported <- paste0(selected,": ",substr(trimws(text[selected]),1L,160L))
  final <- if (i<length(sections)) sections[i+1L]-1L else length(lines)
  record <- grep("^[0-9]+: ",lines[(sections[i]+1L):final],value=TRUE)
  stopifnot(identical(reported,record))
  annotations[[name]] <- data.table(source=tsv,object=release[path==tsv,object],line=selected,text=reported)
}
annotations <- rbindlist(annotations)
fwrite(annotations,file.path(out,"numeric_labels.tsv"),sep="\t")
cat(nrow(annotations),"original annotation lines,",length(edits),"later edits,",length(add),"new copies matched\n")
print(revisions)
cat("The requested file scopes agree. This does not recover the missing historical commit IDs.\n")
