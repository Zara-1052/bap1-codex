# 94_scale_review/section_94n14_reference_lineage.R
# Which identifiers and citation details can be recovered from the original records?
# Unit    One literature record, archived correction or source receipt.
# Inputs  Reference ledger, metadata and correction logs, preserved local Europe PMC JSON.
# Outputs 94_scale_review/sources/{receipt_links,formatted_citations,edited_fields,
#         publisher_dates,reading_tiers,year_counts,reference_identity}.tsv.
# From research/R in mariner_env run
# Rscript 94_scale_review/section_94n14_reference_lineage.R

source("94_scale_review/evidence_files.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archives <- file.path(work,c("downloads/literature","retained/polycomb/downloads/literature"))
# HTML entity decoding and a Python literal parser read the old metadata
# format. No source from the old scripts is executed.
html <- reticulate::import("html",convert=TRUE)
ast <- reticulate::import("ast",convert=TRUE)
decode <- function(x) vapply(x,html$unescape,character(1),USE.NAMES=FALSE)

# 1. Preserve the source ledger exactly by row. A reference can cite
# several different logs. Check each file before counting access tiers.
links <- do.call(rbind,lapply(seq_len(nrow(registry)),function(i) {
  d <- registry[i,]
  paths <- strsplit(d$evidence_log,"; ",fixed=TRUE)[[1]]
  files <- file.path(study,paths)
  data.frame(id=d$id,access=d$access_tier,file=paths,bytes=file.size(files),
            sha256=vapply(files,digest::digest,"",file=TRUE,algo="sha256"),row.names=NULL)
}))
if (any(is.na(links$bytes) | links$bytes==0L)) {
  print(subset(links,is.na(bytes) | bytes==0L))
  stop("Missing or empty source receipt")
}
tiers <- as.data.frame(table(tier=registry$access_tier))
years <- as.data.frame(table(year=registry$year))
print(tiers)
print(years)
source_table(tiers,"reading_tiers.tsv")
source_table(years,"year_counts.tsv")
source_table(links,"receipt_links.tsv")

# 2. In the archived citation formatter, use up to three authors and
# prefer the journal abbreviation to the journal title. A 160-character
# prefix survives for every PMID. Some independent local core records
# also allow a new, complete formatting pass.
coalesce <- function(x,y) if (is.null(x) || !nzchar(x)) y else x
format_citation <- function(record) {
  journal <- record$journalInfo
  name <- coalesce(journal$journal$isoabbreviation,journal$journal$title)
  issue <- coalesce(journal$issue,"")
  pages <- coalesce(record$pageInfo,"")
  year <- coalesce(journal$yearOfPublication,record$pubYear)
  authors <- strsplit(record$authorString,", ",fixed=TRUE)[[1]]
  lead <- paste(head(authors,3L),collapse=", ")
  if (length(authors)>3L) lead <- paste0(lead,", et al.")
  title <- sub("[.]+$","",record$title)
  location <- paste0(name," ",coalesce(journal$volume,""),
    if (nzchar(issue)) paste0("(",issue,")") else "",if (nzchar(pages)) paste0(":",pages) else "")
  paste0(lead," ",title,". ",location," (",year,")")
}
lines <- load_lines("fill_citations.log")
i <- grep("^[0-9]+ -> ",lines)
receipts <- data.frame(line=i,pmid=sub(" -> .*","",lines[i]),prefix=sub("^[0-9]+ -> ","",lines[i]))
receipts$characters <- nchar(receipts$prefix)
receipts$decoded <- decode(receipts$prefix)
j <- match(receipts$pmid,registry$pmid)
stopifnot(!anyNA(j),!anyDuplicated(j))
receipts$id <- registry$id[j]
receipts$matches <- startsWith(registry$citation[j],receipts$decoded)
receipts$complete_prefix <- nchar(registry$citation[j])==nchar(receipts$decoded)
receipts$json <- receipts$formatted <- NA_character_
for (i in seq_len(nrow(receipts))) {
  r <- registry[j[i],]
  if (is.na(r$pmcid)) next
  possible <- file.path(archives,paste0(r$pmcid,".json"))
  available <- possible[file.exists(possible)]
  if (!length(available)) next
  if (length(available)>1L) stopifnot(length(unique(tools::md5sum(available)))==1L)
  core <- jsonlite::read_json(available[1],simplifyVector=FALSE)
  stopifnot(core$pmid==r$pmid,tolower(core$doi)==tolower(r$doi))
  receipts$json[i] <- available[1]
  receipts$formatted[i] <- decode(format_citation(core))
}
receipts$full_equal <- receipts$formatted==registry$citation[j]
print(with(receipts,table(matches,complete_prefix)))
print(subset(receipts,!is.na(json),select=c(id,full_equal)))
source_table(receipts,"formatted_citations.tsv")

# 3. Parse the historical literal replacement dictionary. The
# original table from before these edits is absent. Record every
# changed field with its intended text and test the final record.
script <- load_lines("code/fix_references.py",study)
begin <- grep("^upd = ",script)
end <- which(script=="}" & seq_along(script)>begin)[1L]
literal <- sub("^upd = ","",paste(script[begin:end],collapse="\n"))
edits <- ast$literal_eval(literal)
changes <- do.call(rbind,lapply(names(edits),function(id) {
  fields <- edits[[id]]
  row <- registry[registry$id==id,]
  stopifnot(nrow(row)==1L)
  data.frame(id,field=names(fields),proposed=unlist(fields,use.names=FALSE),
         present=unlist(row[names(fields)],use.names=FALSE),row.names=NULL)
}))
changes$same <- changes$proposed==changes$present
print(with(changes,table(field,same)))
source_table(changes,"edited_fields.tsv")

# 4. The separate Crossref trace preferred print year to online
# publication year. Preserve the Europe PMC year and add that alternate
# date explicitly. Neither date changes article identity.
logs <- load_lines("fetch_pmc.log",followup)
entry <- strsplit(logs[grepl("\t",logs,fixed=TRUE)],"\t",fixed=TRUE)
by_id <- split(entry,vapply(entry,"[","",1))
publisher <- do.call(rbind,lapply(by_id,function(records) {
  names(records) <- vapply(records,"[","",2)
  a <- records$crossref
  b <- records$epmc
  stopifnot(length(a)==6L,length(b)==7L,tolower(a[3])==tolower(b[4]))
  data.frame(id=a[1],doi=a[3],pmid=b[3],pmcid=ifelse(b[7]=="None",NA,b[7]),
    bytes=if (is.null(records$pmc)) NA_integer_ else as.integer(sub(" bytes","",records$pmc[4])),
    print_first=as.integer(a[6]),epmc=as.integer(b[5]),year_differs=a[6]!=b[5])
}))
i <- match(publisher$id,registry$id)
stopifnot(!anyNA(i),all(tolower(publisher$doi)==tolower(registry$doi[i])),
          all(publisher$pmid==registry$pmid[i]))
print(subset(publisher,year_differs))
source_table(publisher,"publisher_dates.tsv")
identity <- registry[c("id","doi","pmid","pmcid","year","type","access_tier")]
identity$print_first <- publisher$print_first[match(identity$id,publisher$id)]
identity$display_year <- ifelse(!is.na(identity$print_first),identity$print_first,as.integer(identity$year))
identity$receipt_count <- as.integer(table(factor(links$id,levels=identity$id)))
identity$formatted_again <- identity$id %in% receipts$id[!is.na(receipts$formatted)]
source_table(identity,"reference_identity.tsv")
cat("Saved",nrow(identity),"rows and",nrow(changes),"documented edits in",evidence,"\n")
