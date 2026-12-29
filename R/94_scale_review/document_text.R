# 94_scale_review/document_text.R
# Read locally available XML or HTML only. Recover the two distinct
# plain-text conversions, sentence clipping and context clipping.
source("shared/formats.R")
html_decoder <- reticulate::import("html",convert=TRUE)
article_text <- function(path) {
  raw <- rawToChar(readBin(path,"raw",n=file.size(path)))
  raw <- iconv(raw,from="UTF-8",to="UTF-8",sub="\uFFFD")
  spaces <- function(x) gsub("(*UCP)\\s+"," ",x,perl=TRUE)
  tags <- function(x) gsub("<[^>]+>"," ",x,perl=TRUE)
  plain <- html_decoder$unescape(spaces(tags(raw)))
  no_script <- gsub("(?is)<script.*?</script>|<style.*?</style>"," ",raw,perl=TRUE)
  secondary <- spaces(html_decoder$unescape(tags(no_script)))
  list(raw=raw,body=grepl("<body",raw,fixed=TRUE),primary=plain,secondary=secondary)
}
sentences <- function(x) {
  parts <- strsplit(x,"(*UCP)(?<=[.!?])\\s+(?=[A-Z(])",perl=TRUE)[[1L]]
  trimws(parts,whitespace="[\\h\\v]")
}
# A primary display may contain at most n matching sentences. The
# default is six, but the historical calls also used larger limits.
sentence_search <- function(x,pattern,n=6L) {
  s <- sentences(x)
  i <- head(grep(pattern,s,ignore.case=TRUE,perl=TRUE),n)
  data.frame(sentence=i,display=substring(s[i],1L,600L))
}
# The independent search counts every non-overlapping match and then
# displays the first six at a specified number of characters either side.
context_search <- function(x,pattern,margin) {
  m <- gregexpr(pattern,x,perl=TRUE,ignore.case=TRUE)[[1L]]
  width <- attr(m,"match.length")
  i <- which(m>0L)
  shown <- head(i,6L)
  left <- pmax(1L,m[shown]-margin)
  right <- pmin(nchar(x),m[shown]+width[shown]-1L+margin)
  list(n=length(i),start=as.integer(m[i]),length=as.integer(width[i]),
       displays=if (length(shown)) paste0("  ...",substring(x,left,right),"...") else character())
}
