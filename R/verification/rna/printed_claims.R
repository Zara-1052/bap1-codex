# Numeric claims read from the archived chapter text. The final shown
# decimal determines a half-unit rounding interval. Use no tolerance
# for counts. The exact unrounded value is always retained.
printed_claim <- function(place,values,written,counts=FALSE) {
  text <- strsplit(written," +")[[1L]]
  stopifnot(length(text)==length(values),!anyNA(values))
  digits <- ifelse(grepl(".",text,fixed=TRUE),nchar(sub("^.*[.]","",text)),0)
  allowance <- if (counts) 0 else .5*10^(-digits)
  names_to_use <- names(values)
  if (is.null(names_to_use)) names_to_use <- as.character(seq_along(values))
  difference <- as.numeric(values)-as.numeric(text)
  data.frame(location=place,quantity=names_to_use,written=text,actual=as.numeric(values),
             difference,allowance,agrees=abs(difference)<=allowance)
}
save_claims <- function(records,path) {
  summary <- data.table::rbindlist(records)
  write_precise(summary,path)
  print(summary[, .N,by=agrees])
  if (any(!summary$agrees)) print(summary[agrees==FALSE])
  cat("Saved",nrow(summary),"printed comparisons in",path,"\n")
}
