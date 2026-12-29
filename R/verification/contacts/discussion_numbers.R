# Helpers for the numerical verification of selected lab-meeting pages.
# Read the release inventory and HTML after the R estimates are complete.
# The main 97 meeting chapter handles layout, source versions and crops.
source("verification/contacts/compare.R")
discussion <- "../discussion"
build <- file.path(discussion,"astra-lab-meeting/build")
release <- jsonlite::fromJSON(file.path(build,"release/inventory.json"),simplifyVector=FALSE)
web <- xml2::read_html(file.path(discussion,"BAP1-lab-meeting.html"),encoding="UTF-8")

# Dates, figure IDs and internal slide numbers are document identifiers.
# Keep doses, thresholds, sample sizes and printed effect signs.
numbers <- function(x) {
  x <- gsub("−","-",x)
  x <- gsub("Dec(ember)? 20|slide 11|[0-9]{2}:[0-9]{2} UTC","",x,perl=TRUE)
  token <- "(?<![[:alnum:]_:])[+-]?(?:[0-9]{1,3}(?:,[0-9]{3})+|[0-9]+(?:[.][0-9]+)?|[.][0-9]+)%?(?![[:alnum:]_:])"
  regmatches(x,gregexpr(token,x,perl=TRUE))[[1]]
}
release_text <- function(pages) {
  out <- list()
  for (i in pages) {
    slide <- release[[i]]
    for (field in setdiff(names(slide),c("kind","pic","src","widths","refs"))) {
      blocks <- slide[[field]]
      for (j in seq_along(blocks)) {
        key <- paste0("release",i,"_",field,if(length(blocks)>1) j else "")
        out[[key]] <- paste(unlist(blocks[[j]]),collapse=" ")
      }
    }
  }
  out
}
html_text <- function(pages) {
  out <- list()
  for (i in pages) {
    page <- xml2::xml_find_first(web,paste0("//section[@id='s",i,"']"))
    text <- xml2::xml_text(xml2::xml_find_all(page,".//main//text()"))
    out[[paste0("html",i)]] <- paste(text,collapse=" ")
  }
  out
}

# Associate each occurrence of a number with one quantity. Check that
# no unassigned numerical passage or excess token can disappear silently.
compare_display <- function(text,lookup,values) {
  tokens <- lapply(text,numbers)
  labels <- names(tokens)[lengths(tokens)>0]
  if (!setequal(labels,names(lookup))) {
    print(setdiff(labels,names(lookup)))
    print(setdiff(names(lookup),labels))
    stop("Unmapped numerical passage")
  }
  rbindlist(lapply(labels,function(key) {
    fields <- lookup[[key]]
    printed <- tokens[[key]]
    if(length(fields)!=length(printed)) {
      print(c(key,text[[key]],printed,fields))
      stop("Wrong number of estimates in ",key)
    }
    values_here <- values[fields]
    if(anyNA(values_here)) stop("Missing estimate ",fields[which(is.na(values_here))[1]])
    number <- gsub("[%,]","",printed)
    digits <- ifelse(grepl("[.]",number),nchar(sub("^.*[.]","",number)),0L)
    rounded <- mapply(function(value,d) sprintf("%.*f",d,value),values_here,digits)
    data.table(location=key,position=seq_along(fields),quantity=fields,value=unname(values_here),
      digits,displayed=printed,checked=rounded,agree=as.numeric(number)==as.numeric(rounded))
  }))
}
