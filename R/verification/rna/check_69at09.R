# verification/rna/check_69at09.R
# Rscript verification/rna/check_69at09.R from research/R in mariner_env
# Check the two primary reports and the separate audit against unrounded
# R estimates. For each printed number require the same last-place rounding.
source("shared/precision.R")
root <- "69_age_transfer/tables"
proof <- "verification/rna"
docs <- c(prefix="../investigations/granule_dna/README.md",
          complete="../investigations/granule_dna/complete.md",review="../reviews/age_transfer/README.md")
records <- read.delim(file.path(root,"reported_quantities.tsv"))
content <- lapply(docs,readLines,encoding="UTF-8")
numbers <- function(name,line) {
  text <- gsub("\\]\\([^)]+\\)","]",content[[name]][line])
  pattern <- "(?<![A-Za-z0-9])[-+−]?(?:[0-9]{1,3}(?:,[0-9]{3})+|[0-9]+\\.[0-9]+|[0-9]{3,})(?![A-Za-z0-9])"
  tokens <- regmatches(text,gregexpr(pattern,text,perl=TRUE))[[1]]
  # The 500 bp window size is a definition, outside the result list.
  if ((name=="complete" && line==48L) || (name=="review" && line==10L)) tokens <- setdiff(tokens,"500")
  tokens
}
units <- unique(records[c("document","line")])
entries <- lapply(seq_len(nrow(units)),function(i) {
  document <- units$document[i]
  line <- units$line[i]
  x <- records[records$document==document & records$line==line,]
  values <- numbers(document,line)
  if (nrow(x)!=length(values)) {
    print(x)
    print(values)
    stop("Unassigned tokens at ",document," ",line)
  }
  digits <- ifelse(grepl("[.]",values),nchar(sub("^.*[.]","",values)),0L)
  written <- as.numeric(gsub(",","",sub("−","-",values,fixed=TRUE),fixed=TRUE))
  direct <- as.numeric(sprintf("%.*f",digits,x$value))
  if (any(digits==0L & direct!=x$value)) stop("Unexpected non-integer at ",document," ",line)
  data.frame(x,written,digits,direct,difference=direct-written,
             changed_sign=sign(direct)!=sign(written),
             round_via_extra_digit=as.numeric(sprintf("%.*f",digits,
                   as.numeric(sprintf("%.*f",digits+1L,x$value)))))
})
audit <- do.call(rbind,entries)
print(table(audit$document,audit$difference==0))
changed <- subset(audit,difference!=0)
print(changed,digits=12)
write_precise(audit,file.path(proof,"69at09.tsv"))
write_precise(changed,file.path(proof,"69at09_rounding.tsv"))
