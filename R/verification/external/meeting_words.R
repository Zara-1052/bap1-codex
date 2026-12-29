# verification/external/meeting_words.R
# Link a computed value to the exact cell, sentence or spoken note in
# the relevant edition. Target is explicit for words and sign phrases.
source("shared/precision.R")
table97 <- function(id) read.delim(file.path("97_meeting/tables",paste0(id,".tsv")),
    quote='"',na.strings=character())
words <- table97("wording")
cac <- readLines("../discussion/cac.md")
claim <- function(edition,page,field,description,printed,value,target=NULL,decimals=NULL) {
    text <- if(edition=="cac") cac[page] else words$text[words$edition==edition &
        words$slide==page & words$field==field]
    stopifnot(length(value)==1L,length(text)==1L)
    if(!grepl(printed,text,fixed=TRUE)) stop(page," ",field,": expected ",printed," in ",text)
    literal <- sub("−","-",gsub(",","",printed,fixed=TRUE),fixed=TRUE)
    if(is.null(target)) target <- as.numeric(literal)
    if(is.null(decimals)) decimals <- if(grepl(".",literal,fixed=TRUE))
        nchar(sub(".*[.]","",literal)) else 0L
    # Integers denote exact decisions unless a printed mean rounded
    # to a whole number is explicitly identified by the caller.
    rounded <- if(decimals==0L) value else round(value,abs(decimals))
    if(decimals==-1L) rounded <- round(value)
    data.frame(edition,page,field,description,printed,value,target,rounded,
        matched=rounded==target,source_text=text)
}
html <- function(i,...) claim("html",i,...)
release <- function(i,...) claim("release",i,...)
save_claims <- function(x,id) {
    path <- paste0("verification/external/97mt",id,"_entries.tsv")
    write_precise(x,path)
    print(table(x$edition,x$matched,useNA="ifany"))
    if(!all(x$matched)) {
        print(x[!x$matched,setdiff(names(x),"source_text")])
        stop("Review ",path)
    }
    cat(nrow(x),"printed quantities checked in",path,"\n")
}
