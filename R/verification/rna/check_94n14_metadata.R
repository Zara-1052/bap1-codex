# From research/R in mariner_env   Rscript verification/rna/check_94n14_metadata.R
# Optional local corroboration of the 94n14 ledger, limited to its
# existing identifiers. No network client or search endpoint is used.
# JATS metadata and references cannot re-create a missing Europe PMC response.
suppressPackageStartupMessages(library(xml2))
source("94_scale_review/evidence_files.R")
out <- Sys.getenv("SCALE_METADATA_OUT","verification/rna")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
directories <- c(standard=file.path(work,"downloads/literature"),
     polycomb=file.path(work,"retained/polycomb/downloads/literature"),
     synthesis=file.path(work,"scratch/synthesis_mechanism/downloads/literature"),
     other=Sys.getenv("BAP1_SCALE_XML",""))
directories <- directories[dir.exists(directories) & nzchar(directories)]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
inventory <- do.call(rbind,lapply(names(directories),function(name) {
  files <- list.files(directories[[name]],pattern="^PMC[0-9]+[.]xml$",full.names=TRUE)
  data.frame(origin=name,pmcid=sub("[.]xml$","",basename(files)),bytes=file.size(files),
             sha256=vapply(files,digest::digest,"",file=TRUE,algo="sha256"),row.names=NULL)
}))
inventory$first <- !duplicated(inventory$pmcid)
cat(nrow(inventory),"local XML copies of",sum(inventory$first),"distinct articles\n")
normalize <- function(text) tolower(gsub("[^[:alnum:]]","",text))
tidy <- function(text) trimws(gsub("[[:space:]]+"," ",text))
first <- function(node,path) tidy(xml_text(xml_find_first(node,path)))
lookup <- function(ids) {
  ids <- tolower(ids)
  target <- rbind(match(ids,tolower(registry$pmid),incomparables=NA),
             match(ids,tolower(registry$pmcid),incomparables=NA),
             match(ids,tolower(registry$doi),incomparables=NA))
  unique(as.integer(target[!is.na(target)]))
}
initials <- function(node) {
  surname <- first(node,"surname")
  given <- first(node,"given-names")
  initials <- paste(substr(strsplit(given,"[ .-]+")[[1]],1,1),collapse="")
  paste(surname,initials)
}

# 1. Only the front matter of a target article can supply its own
# bibliographic record. Use the recorded journal abbreviation and
# preserve unknown issue numbers. Do not impute a missing issue.
direct <- function(doc,row) {
  front <- xml_find_first(doc,"//front")
  info <- xml_find_first(front,"article-meta")
  pmid <- first(info,"article-id[@pub-id-type='pmid']")
  doi <- first(info,"article-id[@pub-id-type='doi']")
  author <- xml_find_all(info,"contrib-group/contrib[@contrib-type='author']/name")
  if (!length(author)) author <- xml_find_all(info,"contrib-group/contrib/name")
  people <- paste(vapply(head(author,3L),initials,""),collapse=", ")
  if (length(author)>3L) people <- paste0(people,", et al.")
  title <- sub("\\.+$","",first(info,"title-group/article-title"))
  journal <- first(front,"journal-meta/journal-id[@journal-id-type='nlm-ta']")
  volume <- first(info,"volume")
  issue <- first(info,"issue")
  year <- unique(xml_text(xml_find_all(info,"pub-date/year")))
  stopifnot(length(year)==1L)
  location <- first(info,"elocation-id")
  if (is.na(location)) location <- paste(first(info,"fpage"),first(info,"lpage"),sep="-")
  emitted <- paste0(people," ",title,". ",journal," ",volume,if (is.na(issue)) "" else paste0("(",issue,")"),
                 ":",location," (",year,")")
  stopifnot(row$pmid==pmid,tolower(row$doi)==tolower(doi))
  data.frame(id=row$id,pmid,doi,journal,volume,issue,location,year,
    prefix_agrees=startsWith(row$citation,people),title_agrees=grepl(normalize(title),normalize(row$citation),fixed=TRUE),
    year_agrees=row$year==year,whole_equal=emitted==row$citation,
    normalized_equal=normalize(emitted)==normalize(row$citation))
}

# 2. For an unavailable article a different paper's reference list can
# corroborate an identifier. Retain repeated mentions separately.
# Compare a title only where a structured title was supplied.
chosen <- inventory[inventory$first,]
own <- references <- list()
for (i in seq_len(nrow(chosen))) {
  f <- chosen[i,]
  path <- file.path(directories[f$origin],paste0(f$pmcid,".xml"))
  doc <- read_xml(path,options=c("NONET","RECOVER"))
  j <- match(f$pmcid,registry$pmcid)
  if (!is.na(j)) own[[f$pmcid]] <- direct(doc,registry[j,])
  entries <- xml_find_all(doc,"//ref[.//pub-id]")
  identifiers <- xml_find_all(entries,".//pub-id",flatten=FALSE)
  for (k in seq_along(entries)) {
    ids <- tidy(xml_text(identifiers[[k]]))
    row <- lookup(ids)
    if (!length(row)) next
    if (length(row)>1L) stop("Conflicting accession on ",f$pmcid," reference ",k)
    goal <- registry[row,]
    item <- entries[[k]]
    title <- first(item,".//article-title")
    printed_year <- first(item,".//year")
    formatted <- normalize(goal$citation)
    references[[length(references)+1L]] <- data.frame(
      citing=f$pmcid,reference=xml_attr(item,"id"),entry=k,id=goal$id,
      pmid=any(ids==goal$pmid,na.rm=TRUE),pmcid=any(ids==goal$pmcid,na.rm=TRUE),
      doi=any(tolower(ids)==tolower(goal$doi),na.rm=TRUE),year=printed_year,
      matching_year=goal$year==printed_year,
      matching_title=if (is.na(title)) NA else grepl(normalize(title),formatted,fixed=TRUE))
  }
}
evidence_direct <- do.call(rbind,own)
evidence_indirect <- do.call(rbind,references)
print(evidence_direct[c("id","prefix_agrees","title_agrees","year_agrees","whole_equal","normalized_equal")])
print(with(evidence_indirect,table(matching_year,matching_title,useNA="always")))
support <- registry[c("id","pmid","pmcid","doi")]
support$own_xml <- support$id %in% evidence_direct$id
support$other_articles <- vapply(support$id,function(id)
  length(unique(evidence_indirect$citing[evidence_indirect$id==id])),integer(1))
cat(sum(support$own_xml),"directly examined,",sum(support$other_articles>0L),
    "with at least one other reference,",sum(!support$own_xml & support$other_articles>0L),
    "with indirect evidence only\n")
write_precise(inventory,file.path(out,"94n14_xml_inventory.tsv"))
write_precise(evidence_direct,file.path(out,"94n14_front_matter.tsv"))
write_precise(evidence_indirect,file.path(out,"94n14_reference_lists.tsv"))
write_precise(support,file.path(out,"94n14_identifier_support.tsv"))
