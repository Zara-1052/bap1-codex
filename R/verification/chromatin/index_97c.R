# Rscript verification/chromatin/index_97c.R
# Combine the exact-wording checks only after running all 97c comparisons.
# This is an index of statements. One quoted cell may be evaluated several
# ways. Independent membership, raw data and model checks remain separate.
source("verification/chromatin/discussion/check_display.R")
receipts <- list.files(proof,pattern="^97c[0-9]{2}[a-z]?[.]tsv$")
read_checked <- function(name) {
  path <- file.path(proof,name)
  # Preserve signs and trailing zeroes in the literal source token.
  d <- read.delim(path,colClasses=c(location="character",shown="character",
                   quantity="character",explanation="character"),check.names=FALSE)
  d$receipt <- path
  d
}
x <- rbindlist(lapply(receipts,read_checked))
stopifnot(!anyDuplicated(x,by=c("location","quantity")),all(file.exists(x$table)))
x[,source_id:=substr(location,1,1)]
x[,number:=as.integer(sub("^.([0-9]+).*$","\\1",location))]
x[,note:=ifelse(grepl("n",location),sub(".*n","",location),"")]
paths <- c(N="../discussion/normalization-issue.md",K="../discussion/h3k36me2.md",
           A="../discussion/BAP1-lab-meeting.html",S="../discussion/astra-lab-meeting/build/release/inventory.json")
x[,source:=unname(paths[source_id])]
setorder(x,source_id,number,note)
stopifnot(!anyNA(x$source),all(file.exists(x$source)),
    setequal(x[source_id=="A",number],c(4,5,6,24,27,28)),
    setequal(x[source_id=="S",number],c(3,10,16,20,22)))
text_matches <- mapply(function(location_id,s) grepl(s,passage(location_id),fixed=TRUE),x$location,x$shown)
if (!all(text_matches)) { print(x[!text_matches][1]);stop("Changed source wording") }
# A source may present an approximation or an additional rounding
# step. Keep those separate from literal rounding disagreements.
reasons <- data.table(location=c("A5","N50","N50","N53","N64","N189"),
   quantity=c("mean membership","Ctrl5 multiplier in formula","Ctrl5 ratio of measured totals",
        "Mut6 multiplier in formula","May percentile total","approximate percent"),
   issue=c("approximation","formula","measured ratio","formula","direct conversion","approximation"))
missed <- x[matches_display==FALSE]
keys <- c("location","quantity")
stopifnot(!nrow(missed[!reasons,on=keys]),!nrow(reasons[!missed,on=keys]),
          all(nzchar(missed$explanation)))
differences <- missed[reasons,on=keys]
setcolorder(x,c("source","location","number","note","quantity","shown","calculated",
    "units","rendered","matches_display","explanation","table","receipt",setdiff(names(x),
    c("source","location","number","note","quantity","shown","calculated","units","rendered",
      "matches_display","explanation","table","receipt"))))
print(x[,.(rows=.N,locations=uniqueN(location),matches=sum(matches_display)),by=source_id])
print(differences[,.(location,quantity,shown,calculated,issue)])
write_precise(x,file.path(proof,"statements.tsv"))
write_precise(differences,file.path(proof,"rounding.tsv"))
identity <- data.frame(id=names(paths),source=unname(paths),
      sha256=vapply(paths,function(s)digest::digest(file=s,algo="sha256"),""))
write_precise(identity,file.path(proof,"sources.tsv"))
cat("Indexed",nrow(x),"comparisons from",length(receipts),"receipts\n")

