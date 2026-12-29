# Compare the released wording with the corresponding calculated cells.
# The documents and source programs enter only these verification scripts.
source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
proof <- "verification/chromatin/discussion"
tables <- "97_chromatin_discussion/tables"
notes <- "../discussion"
normalization <- readLines(file.path(notes,"normalization-issue.md"),warn=FALSE)
k36 <- readLines(file.path(notes,"h3k36me2.md"),warn=FALSE)
deck <- jsonlite::read_json(file.path(notes,"astra-lab-meeting/build/release/inventory.json"))
earlier <- xml2::read_html(file.path(notes,"BAP1-lab-meeting.html"),options="NONET",encoding="UTF-8")
# N and K use line numbers. A uses the section ID of the earlier HTML
# presentation. S refers to a current slide, with n1, n2 etc for notes.
passage <- function(id) {
  source <- substr(id,1,1)
  key <- substring(id,2)
  parts <- strsplit(key,"n",fixed=TRUE)[[1]]
  number <- as.integer(parts[1])
  switch(source,N=normalization[number],K=k36[number],
    A=xml2::xml_text(xml2::xml_find_first(earlier,sprintf("//section[@id='s%d']",number))),
    S={
      slide <- deck[[number]]
      if (length(parts)>1) slide$n[[as.integer(parts[2])]] else
        paste(unlist(slide[intersect(names(slide),c("title","sub","data","take","lead","body","end"))]),collapse=" ")
    },stop("Unknown record ",id))
}
# 'shown' is a literal from the source, including its decimal precision.
# The explicit target for words like 'four' or 'about half' is supplied
# by each caller. Keep the direct rounding decision even for approximations.
claim <- function(id,quantity,shown,calculated,places,table,units="log2",explanation="",
                  target=as.numeric(gsub("[,%×~]","",chartr("−","-",shown)))) {
  stopifnot(length(calculated)==1L,is.finite(calculated),length(id)==1L,
            is.finite(target),length(shown)==1L,file.exists(file.path(tables,table)))
  part <- passage(id)
  if (!length(part) || is.na(part) || !grepl(shown,part,fixed=TRUE)) stop("Missing ",shown," at ",id)
  printed <- if (places<0) calculated else round(calculated,places)
  exact <- isTRUE(printed==target)
  if (!exact && !nzchar(explanation)) stop(id," ",quantity," expected ",target," obtained ",calculated)
  data.frame(location=id,quantity,shown,target,calculated,places,units,
     rendered=printed,delta=calculated-target,matches_display=exact,explanation,
     table=file.path(tables,table),row.names=NULL)
}
save_checks <- function(name,record) {
  values <- as.data.frame(record)
  if (anyDuplicated(values[c("location","quantity")])) stop(name," duplicate measurement")
  write_precise(values,file.path(proof,paste0(name,".tsv")))
  cat(name,nrow(values),"quantities,",sum(values$matches_display),"exact at displayed precision\n")
  print(values[!values$matches_display,c("location","quantity","shown","calculated","rendered")])
}
fresh <- function(name) as.data.table(read.delim(file.path(tables,paste0(name,".tsv")),check.names=FALSE))
read_source <- function(file) as.data.table(read.delim(file,check.names=FALSE,na.strings=c("NA","")))

