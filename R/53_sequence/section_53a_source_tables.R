# 53_sequence/section_53a_source_tables.R
# Which published supplemental files define the sequence controls?
# Unit: a distinct supplementary file referenced by a retained article XML.
# Inputs: archived PMC XMLs, source URLs and saved downloads.
# Outputs: 53_sequence/tables/{public,dnmt,dnmt1}_tables.tsv
# Working directory: research/R
# Rscript 53_sequence/section_53a_source_tables.R

suppressPackageStartupMessages(library(xml2))
source("shared/precision.R")
tables <- "53_sequence/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
articles <- file.path(work,"downloads/literature")
supplements <- file.path(work,"downloads/sequence")
series <- list(public=c("PMC13659243","PMC9451156","PMC8786823","PMC7797059","PMC7364778","PMC9530848"),
               dnmt="PMC7335073",dnmt1="PMC7381644")
hash_file <- function(path) digest::digest(file=path,algo="sha256")

# 1. Recover the filenames from the article, including supplemental
# files that were not ultimately used as predictors. A reference may
# appear more than once. URLs identify the retained download version.
supplement_list <- function(article) {
  stem <- file.path(articles,article)
  xml <- paste0(stem,".xml")
  link <- trimws(readLines(paste0(stem,".source"),warn=FALSE)[1])
  stopifnot(startsWith(link,"https://pmc-oa-opendata.s3.amazonaws.com/"))
  doc <- read_xml(xml)
  elements <- xml_find_all(doc,"//*[local-name()='media' or local-name()='supplementary-material']")
  urls <- xml_attr(elements,"xlink:href",ns=c(xlink="http://www.w3.org/1999/xlink"))
  files <- sort(unique(na.omit(urls)),method="radix")
  stopifnot(all(basename(files)==files),!any(startsWith(files,".")))
  rows <- lapply(files,function(filename) {
    name <- paste(article,filename,sep="_")
    path <- file.path(supplements,name)
    if (!file.exists(path)) stop("Missing retained supplement ",path)
    contents <- "[]"
    if (grepl("\\.(xlsx|zip)$",name)) {
      listing <- unzip(path,list=TRUE)
      status <- system2("unzip",c("-tqq",shQuote(path)),stdout=FALSE,stderr=FALSE)
      if (status!=0L) stop("Archive check failed for ",path)
      if (endsWith(name,".zip")) {
        items <- sprintf("('%s', %.0f)",listing$Name,listing$Length)
        contents <- paste0("[",paste(items,collapse=", "),"]")
      }
    } else {
      stopifnot(endsWith(name,".pdf"),rawToChar(readBin(path,what="raw",n=4))=="%PDF")
    }
    data.frame(article,xml_sha256=hash_file(xml),url=paste0(dirname(link),"/",filename),
               name,bytes=file.size(path),sha256=hash_file(path),contents)
  })
  dplyr::bind_rows(rows)
}

# 2. Keep the two methyltransferase tables separate from the broader
# search because the DNMT1 series was an additional comparison.
for (name in names(series)) {
  manifest <- dplyr::bind_rows(lapply(series[[name]],supplement_list))
  print(manifest[c("article","name","bytes")])
  file <- file.path(tables,paste0(name,"_tables.tsv"))
  write_precise(manifest,file)
  cat(nrow(manifest),"source files recorded in",file,"\n")
}
