# Rscript verification/core/parse_sections.R
# Non-executing syntax review for the numbered study tree. No archive,
# test replay, package cache, data writer or scientific computation runs.
folders <- list.dirs(".",recursive=FALSE,full.names=FALSE)
folders <- folders[grepl("^[0-9][0-9]_",folders)]
files <- sort(unique(c(list.files(folders,pattern="[.]R$",recursive=TRUE,full.names=TRUE),
                       list.files("shared",pattern="[.]R$",recursive=TRUE,full.names=TRUE))))
errors <- character()
for (path in files) {
  issue <- tryCatch({parse(file=path,keep.source=FALSE); NULL},error=function(e) conditionMessage(e))
  if (!is.null(issue)) {
    cat("Failed",path,issue,"\n")
    errors <- c(errors,path)
  }
}
cat(length(folders),"chapters and",length(files),"R files including",
    sum(grepl("^section_",basename(files))),"numbered sections. Syntax failures",length(errors),"\n")
if (length(errors)) stop("Inspect errors above")
