# 94_scale_review/section_94n16_preprint_versions.R
# Did later preprint versions support the same normalization claims?
# Unit    A dated preprint version and an independent archived text search.
# Inputs  Metadata and expression logs from the second review and 94n15.
# Outputs 94_scale_review/sources/{versions,preprint_terms,preprint_references,
#         metadata_fragments,document_access}.tsv.
# From research/R run
# Rscript 94_scale_review/section_94n16_preprint_versions.R

source("94_scale_review/evidence_files.R")
tests <- read_scale("expression_counts.tsv",evidence)
lines <- load_lines("preprint_metadata.log",followup)
names <- c(Roule2026="GNOMES",Ambani2026="Ambani",Salzler2026="BASIN")

# 1. The printed JSON excerpts stop inside abstracts. Use the
# separate dated metadata lines to identify all five versions.
k <- which(startsWith(lines,"== "))
fragments <- data.frame(line=k+2L,doi=substring(lines[k],4L),
          redirect=as.integer(sub("^doi.org -> ([0-9]+) .*","\\1",lines[k+1L])),
          json_chars=nchar(lines[k+2L]),complete=vapply(lines[k+2L],jsonlite::validate,TRUE),
          sha256=sha(lines[k+2L]))
source_table(fragments,"metadata_fragments.tsv")
j <- grep("^meta_",lines)
z <- strsplit(lines[j]," +")
prefix <- vapply(z,"[","",1L)
v <- as.integer(vapply(z,"[","",2L))
doi <- sub("_","/",sub("[.]json$","",substring(prefix,6L)),fixed=TRUE)
id <- registry$id[match(tolower(doi),tolower(registry$doi))]
document <- paste0(names[id],"_v",v)
status <- strsplit(grep("^[A-Za-z]+_v[0-9]+ [0-9]+ [0-9]+$",lines,value=TRUE)," +")
records <- do.call(rbind,status)
i <- match(document,records[,1])
stopifnot(!anyNA(i),!anyNA(id),!anyDuplicated(document))
versions <- data.frame(line=j,id,doi,document,version=v,date=vapply(z,"[","",3L),
       response=as.integer(records[i,2]),bytes=as.integer(records[i,3]))
versions$has_search <- paste0(versions$document,".xml") %in% tests$document
versions$abstract_phrase <- NA
for (version in v[id=="Salzler2026"]) {
  snippet <- lines[startsWith(lines,paste0(version," "))]
  stopifnot(length(snippet)==1L)
  versions$abstract_phrase[versions$document==paste0("BASIN_v",version)] <-
          grepl("rises as specific signal falls",snippet,fixed=TRUE)
}
print(versions)
source_table(versions,"versions.tsv")

# 2. Compare the counts for identical search expressions across
# versions. A zero is meaningful only for the precise expression
# in the recorded version. Missing full text stays missing.
lookup <- subset(tests,id %in% names(names))
v1 <- subset(lookup,document=="Ambani_v1.xml",select=c(pattern,hits))
v2 <- subset(lookup,document=="Ambani_v2.xml",select=c(pattern,hits))
stopifnot(!anyDuplicated(v1$pattern),!anyDuplicated(v2$pattern))
comparison <- merge(v1,v2,by="pattern",all=TRUE,suffixes=c("_v1","_v2"))
print(comparison)
source_table(comparison,"preprint_terms.tsv")

# 3. The GNOMES cross-reference search printed three bibliography
# entries. Record the identifiers and which is in the review ledger.
text <- load_lines("grep_preprints.log",followup)
k <- grep("^REF ",text)
references <- data.frame(line=k,number=as.integer(sub("^REF c([0-9]+).*","\\1",text[k])),
                 doi=sub("^.* (10[.][0-9]+/[^ ]+) [.] *$","\\1",text[k]))
references$id <- registry$id[match(tolower(references$doi),tolower(registry$doi))]
print(references)
source_table(references,"preprint_references.tsv")

# 4. Document the unavailable source attempts explicitly. In
# particular the vendor absence is a search for two names in one
# guide version. It cannot establish what products exist today.
snap <- load_lines("vendor_snap_cutana.log")
failed <- file.path(primary,"fetch_fulltext.log")
access <- data.frame(source=c("SNAP guide 1.2","Europe PMC full text","BASIN v2"),
    recorded=c("search for ubiquitin/H2AK119","log bytes after timeout","HTTP response code"),
    value=c(as.integer(tail(snap,1L)),file.size(failed),versions$response[versions$document=="BASIN_v2"]))
print(access)
source_table(access,"document_access.tsv")
cat("Saved the version-specific text and retrieval record in",evidence,"\n")
