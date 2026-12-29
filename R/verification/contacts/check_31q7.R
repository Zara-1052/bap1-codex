# The DOCX/PDF generator is a retained presentation tool. Replay it
# privately, checking all text including the numerical examples in 31q5.
source("verification/contacts/compare.R")
library(xml2)
engine <- Sys.getenv("BAP1_PYTHON","/data2/codex/work/environments/astra/bin/python")
packages <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/paper-docs")
root <- "../paper"
scratch <- tempfile("paper_doc_")
dir.create(scratch)
program <- file.path(scratch,"render.py")
source_note <- file.path(root,"Hi-C-review.md")
stopifnot(file.copy(file.path(root,"render.py"),program),file.copy(source_note,scratch))
status <- system2(engine,c("-B",shQuote(program)),env=paste0("PYTHONPATH=",packages))
stopifnot(status==0L)
normalize <- function(text) trimws(gsub("[[:space:]]+"," ",text))
word <- function(path) {
  file <- unz(path,"word/document.xml",open="rb")
  on.exit(close(file))
  root <- xml_ns_strip(read_xml(file))
  ps <- xml_find_all(root,".//w:body//w:p")
  vapply(ps,function(p) paste(xml_text(xml_find_all(p,".//w:t")),collapse=""),"")
}
book <- function(folder) {
  doc <- file.path(folder,"Hi-C-review.docx")
  pdf <- file.path(folder,"Hi-C-review.pdf")
  text <- word(doc)
  pages <- lapply(1:2,function(i) normalize(paste(system2("pdftotext",c("-f",i,"-l",i,pdf,"-"),
                                                   stdout=TRUE),collapse=" ")))
  list(paragraphs=text,pages=unlist(pages))
}
archived <- book(root)
fresh <- book(scratch)
stopifnot(length(fresh$paragraphs)==47L,identical(fresh$paragraphs,archived$paragraphs),
          identical(fresh$pages,archived$pages))
for (paragraph in fresh$paragraphs) {
  if (!any(grepl(normalize(paragraph),fresh$pages,fixed=TRUE))) {
    print(paragraph)
    stop("Missing content in rendered note")
  }
}
sha <- function(x) digest::digest(x,algo="sha256",serialize=FALSE)
manifest <- data.table(part=c(paste0("Word ",1:47),paste0("PDF page ",1:2)),
      original=vapply(c(archived$paragraphs,archived$pages),sha,""),
      replay=vapply(c(fresh$paragraphs,fresh$pages),sha,""))
fwrite(manifest,"verification/contacts/31q7_note.tsv",sep="\t")
cat("Verified",nrow(manifest),"paragraph, cell or page text digests\n")
