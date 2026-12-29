# Rscript verification/chromatin/check_reading.R from research/R
# Can readers reach each numbered section from a chapter guide and
# run it with the command in its header? Also check the listed evidence.
library(data.table)
setDTthreads(1L)
roles <- fread("verification/chromatin/coverage.tsv")
for (column in c("section","output","evidence")) {
  missing <- !file.exists(roles[[column]])
  if (any(missing)) {
    print(roles[which(missing)[1L]])
    stop("Missing ",column)
  }
}
numbered <- sort(unique(grep("/section_[^/]*[.]R$",roles$section,value=TRUE)))
chapters <- unique(sub("/.*$","",numbered))
code <- unique(c(list.files(chapters,"[.]R$",recursive=TRUE,full.names=TRUE),
                 list.files("verification/chromatin","[.]R$",recursive=TRUE,full.names=TRUE)))
for (file in code) tryCatch(invisible(parse(file=file)),
   error=function(e)stop(file," ",conditionMessage(e)))
headers <- vapply(numbered,function(f)paste(readLines(f,n=20L,warn=FALSE),collapse=" "),character(1))
paths <- vapply(numbered,function(f)grepl(paste("Rscript",f),headers[[f]],fixed=TRUE),TRUE)
stopifnot(all(grepl("research/R",headers,fixed=TRUE)),all(paths))

# Check relative file links and visible section commands. This test
# covers Markdown destinations on disk. It does not resolve web links.
guides <- list.files(c(chapters,"verification/chromatin/history"),"[.]md$",recursive=TRUE,full.names=TRUE)
links <- rbindlist(lapply(guides,function(file) {
  lines <- readLines(file,warn=FALSE)
  tokens <- unlist(regmatches(lines,gregexpr("\\]\\([^)]+\\)",lines)))
  raw <- substring(tokens,3L,nchar(tokens)-1L)
  relative <- sub("#.*$","",raw[!grepl("^(http|#|mailto)",raw)])
  if (!length(relative)) return(NULL)
  target <- file.path(dirname(file),relative)
  if (!all(file.exists(target))) stop("Broken link from ",file," to ",relative[which(!file.exists(target))[1L]])
  root <- paste0(normalizePath("."),"/")
  full <- normalizePath(target)
  data.table(guide=file,link=relative,path=ifelse(startsWith(full,root),substring(full,nchar(root)+1L),relative))
}))
incoming <- unique(links[path %in% numbered,.(section=path,guide)])
unlisted <- setdiff(numbered,incoming$section)
if (length(unlisted)) stop("No incoming chapter link for ",unlisted[1L])
setorder(incoming,section,guide)
fwrite(incoming,"verification/chromatin/reading_paths.tsv",sep="\t")
cat(nrow(roles),"roles,",uniqueN(roles$source),"sources,",length(numbered),"numbered sections,",
    length(code),"R files parsed.\n")
cat(nrow(links),"local links from",length(guides),"guides checked. All numbered sections directly linked.\n")
print(roles[,.N,by=status][order(-N)])
