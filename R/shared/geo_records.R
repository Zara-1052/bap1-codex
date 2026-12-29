# shared/geo_records.R
# Read only the named sample records and plain metadata fields from GEO SOFT.
geo_samples <- function(path) {
  connection <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(connection))
  text <- readLines(connection,warn=FALSE)
  starts <- which(startsWith(text,"^SAMPLE = "))
  accessions <- sub("^\\^SAMPLE = ","",text[starts])
  stopifnot(length(starts)>0L,!anyDuplicated(accessions))
  sections <- which(startsWith(text,"^"))
  end <- c(sections,length(text)+1L)[match(starts,sections)+1L]-1L
  samples <- lapply(seq_along(starts),function(j) {
    fields <- text[starts[j]:end[j]]
    fields[startsWith(fields,"!Sample_")]
  })
  setNames(samples,accessions)
}
geo_values <- function(lines,field) {
  prefix <- paste0("!Sample_",field," = ")
  substring(lines[startsWith(lines,prefix)],nchar(prefix)+1L)
}
geo_field <- function(lines,field) {
  values <- geo_values(lines,field)
  if (length(values)!=1L) stop("Expected one ",field,". Found ",length(values))
  values
}
file_sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)
