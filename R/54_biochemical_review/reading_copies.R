# 54_biochemical_review/reading_copies.R
# Recover the two distinct reading formats. The text never leaves
# the authorized machine. Only article metadata and fingerprints are saved.
fingerprint <- function(lines) {
  bytes <- charToRaw(enc2utf8(paste0(paste(lines,collapse="\n"),"\n")))
  data.frame(lines=length(lines),bytes=length(bytes),
      sha256=digest::digest(bytes,algo="sha256",serialize=FALSE))
}

# The original BioC check allowed one ID field. Its retry used a
# second field when the first was empty and kept the same text filter.
bioc_reading <- function(file,accession) {
  stopifnot(file.size(file)<3000000L)
  parts <- jsonlite::read_json(file)[[1]]$documents[[1]]$passages
  meta <- parts[[1]]$infons
  first_id <- meta[["article-id_pmc"]]
  initial <- identical(first_id,accession)
  current <- if (is.null(first_id) || !nzchar(first_id)) meta[["article-id_pmcid"]] else first_id
  if (!identical(current,accession)) stop("Accession mismatch at ",file)
  use <- !vapply(parts,function(p) identical(p$infons$section_type,"REF"),TRUE)
  lines <- vapply(parts[use],function(p) {
    kind <- p$infons$type
    if (is.null(kind)) kind <- "None"
    paste(p$offset,kind,gsub("\n"," ",p$text,fixed=TRUE))
  },"")
  data.frame(initial_ok=initial,doi=meta[["article-id_doi"]],pmid=meta[["article-id_pmid"]],
             fingerprint(lines))
}

# Within an XML element, join all inline text in document order.
# The order of the four blocks matters. The original reader visited
# all body titles before paragraphs, and did not retain references.
xml_reading <- function(file,accession) {
  stopifnot(file.size(file)<2500000L)
  article <- xml2::read_xml(file,options="NONET")
  ids <- xml2::xml_find_all(article,"/article/front/article-meta/article-id")
  values <- setNames(xml2::xml_text(ids),xml2::xml_attr(ids,"pub-id-type"))
  if (!any(c(accession,sub("^PMC","",accession)) %in% values))
    stop("Accession mismatch at ",file)
  paths <- c("/article/front/article-meta/title-group/article-title",
             "/article/front/article-meta/abstract//p","/article/body//title","/article/body//p")
  lines <- unlist(lapply(paths,function(path) {
    text <- xml2::xml_text(xml2::xml_find_all(article,path))
    trimws(gsub("(*UCP)\\s+"," ",text,perl=TRUE))
  }),use.names=FALSE)
  data.frame(initial_ok=NA,doi=unname(values["doi"]),pmid=unname(values["pmid"]),
             fingerprint(lines))
}
