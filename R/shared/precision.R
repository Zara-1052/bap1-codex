# shared/precision.R
# For numerical tables preserve 17 significant decimal digits, including
# positive probabilities smaller than the smallest *normal* double.
# Base sprintf avoids the subnormal-number conversion of data.table 1.17.8
# seen for two adult hmc_p values in the first historical export.
write_precise <- function(x, file, digits = 17L) {
  x <- as.data.frame(x, check.names = FALSE)
  # The local fwrite leaves a compressed header-only export without
  # a trailer. An empty exceptions table is a valid numerical result.
  if (!nrow(x) && grepl("[.]gz$", file)) {
    stream <- gzfile(file,"wt")
    on.exit(close(stream))
    write.table(x,stream,sep="\t",quote=FALSE,row.names=FALSE)
    return(invisible(NULL))
  }
  fields <- names(x)[vapply(x, is.double, TRUE)]
  for (field in fields) {
    value <- x[[field]]
    if (inherits(value, c("Date","POSIXct"))) next
    # bit64 stores signed integers in the bits of an R double. Never
    # interpret those bits as a real number or coerce through double.
    if (inherits(value,"integer64")) {
      x[[field]] <- bit64::as.character.integer64(value)
      next
    }
    text <- sprintf(paste0("%.", digits, "g"), value)
    text[is.na(value)] <- NA_character_
    x[[field]] <- text
  }
  data.table::fwrite(x, file, sep = "\t", na = "NA", quote = "auto")
}
