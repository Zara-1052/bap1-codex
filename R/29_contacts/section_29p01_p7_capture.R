# 29_contacts/section_29p01_p7_capture.R
# Which P7 promoter contacts also had evidence of regulatory activity?
# Unit    one interaction between two HindIII restriction fragments in mm10
# Inputs  retained Riegman article XML and bioRxiv v2 supplement, tables 2 and 3
# Outputs 29_contacts/tables/ source identities, join decisions and p7_contacts.rds
# Working directory research/R
# Rscript 29_contacts/section_29p01_p7_capture.R

library(data.table)
setDTthreads(1L)
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/riegman")
out <- "29_contacts/tables"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
ebi <- "https://www.ebi.ac.uk/europepmc/webservices/rest/PPR898286/"
urls <- c(reviewed.xml="https://cdn.elifesciences.org/preprints/111003/elife-preprint-111003-v1.xml",
          europepmc.xml=paste0(ebi,"fullTextXML"),supplement.zip=paste0(ebi,"supplementaryFiles"))

# 29p01.1  Identify the article and distinguish the reviewed preprint from the v2 data ----
# The first retrieval required the bioRxiv suffix even in the reviewed
# article. Both identifiers identify the study, but only the Europe PMC
# record specifies the release of the supplementary tables used below.
paths <- file.path(folder,names(urls))
sources <- data.table(url=unname(urls),retained_file=names(urls),bytes=file.size(paths),
                      sha256=vapply(paths,digest::digest,"",algo="sha256",file=TRUE))
print(sources)
fwrite(sources,file.path(out,"riegman_sources.tsv"),sep="\t")
papers <- lapply(paths[1:2],xml2::read_xml)
xml_numbers <- function(article) {
  words <- xml2::xml_text(article)
  data.table(author=grepl("Riegman",words,fixed=TRUE),biorxiv=grepl("609103",words,fixed=TRUE),
             reviewed=grepl("10.7554/eLife.111003.1",words,fixed=TRUE))
}
identifiers <- cbind(sources[1:2,.(retained_file)],rbindlist(lapply(papers,xml_numbers)))
print(identifiers)
version <- xml2::xml_find_first(papers[[2]],".//article-version[@article-version-type='number']")
stopifnot(all(identifiers$author & (identifiers$biorxiv | identifiers$reviewed)),
          xml2::xml_text(version)=="2")
fwrite(identifiers,file.path(out,"riegman_identifiers.tsv"),sep="\t")
media <- lapply(papers,function(x) {
  records <- xml2::xml_find_all(x,".//supplementary-material")
  data.table(id=xml2::xml_attr(records,"id"),description=trimws(xml2::xml_text(records)),
             media=vapply(records,function(node)paste(xml2::xml_find_chr(
               xml2::xml_find_all(node,".//media"),"string(@*[local-name()='href'])"),collapse=","),""))
})
fwrite(rbindlist(setNames(media,names(urls)[1:2]),idcol="article"),
       file.path(out,"riegman_supplements.tsv"),sep="\t")

# 29p01.2  Preserve the two original annotations separately ----
# Table 2 reports a bait to promoter-interacting fragment (PIF) link.
# Table 3 restricts to PIFs with ATAC, H3K4me1 and H3K27ac support.
manifest <- utils::unzip(paths[3],list=TRUE)
files <- sprintf("EMS198253-supplement-Suppl_Table_%d.xlsx",2:3)
print(manifest[match(files,manifest$Name),c("Name","Length")])
stopifnot(all(files %in% manifest$Name))
sheets <- utils::unzip(paths[3],files=files,exdir=tempdir())
read_sheet <- function(path) {
  as.data.table(readxl::read_excel(path,sheet=1,na=c("","NA"),trim_ws=FALSE,.name_repair="minimal"))
}
all_calls <- read_sheet(sheets[1])
marked <- read_sheet(sheets[2])
# The last worksheet column can be omitted by a reader when all cells
# are empty. Keep any unexpected content visible before selecting fields.
if (ncol(all_calls)==12L) {
  stopifnot(all(is.na(all_calls[[12L]])))
  all_calls <- all_calls[,1:11,with=FALSE]
}
print(head(marked))
stopifnot(ncol(all_calls)==11L,!anyDuplicated(all_calls$interaction_ID),
          !anyDuplicated(marked$interaction_ID),!anyNA(marked$interaction_ID))

# 29p01.3  Carry interaction membership by ID after checking both positions ----
# Two worksheets can give the same bait a different name. Inspect
# unmatched IDs before using this one-to-one correspondence.
row_of_call <- match(marked$interaction_ID,all_calls$interaction_ID)
missing_ids <- marked[is.na(row_of_call)]
if (nrow(missing_ids)) {
  print(head(missing_ids))
  stop("Table 3 has unrecognized interaction IDs")
}
by_id <- all_calls[row_of_call]
fields <- setdiff(names(marked),"interaction_ID")
different <- as.data.table(lapply(fields,function(k) by_id[[k]]!=marked[[k]]))
setnames(different,fields)
print(colSums(different))
stopifnot(!any(different$bait_position),!any(different$PIF_position))
assignment <- cbind(marked,all_call_row=row_of_call,original_bait=by_id$bait_name,
                    all_fields_match=rowSums(different)==0L)
fwrite(assignment,file.path(out,"marked_p7_ids.tsv.gz"),sep="\t")
contacts <- copy(all_calls)
contacts[,active:=interaction_ID %in% marked$interaction_ID]
stopifnot(sum(contacts$active)==nrow(marked))
print(contacts[,.N,by=.(interaction_type,active)])

# 29p01.4  Interpret each printed range as one-based inclusive ----
# Subtract one from its first base. The exclusive right boundary
# retains the printed integer. Section 29p02 tests this convention.
fragment_bounds <- function(position) {
  invalid <- !grepl("^chr[0-9XYM]+:[0-9]+-[0-9]+$",position)
  if (any(invalid)) stop("Unexpected fragment ",position[which(invalid)[1]])
  fields <- tstrsplit(position,"[:-]")
  bounds <- data.table(chrom=fields[[1]],start=as.integer(fields[[2]])-1L,end=as.integer(fields[[3]]))
  stopifnot(all(bounds$start>=0L & bounds$end>bounds$start))
  bounds
}
bait <- fragment_bounds(contacts$bait_position)
partner <- fragment_bounds(contacts$PIF_position)
stopifnot(all(bait$chrom==partner$chrom))
distance <- abs(bait$start+bait$end-partner$start-partner$end)/2
distance_error_bp <- contacts$interaction_absolute_distance-distance
print(table(distance_error_bp))
stopifnot(max(abs(distance_error_bp))<=1)
contacts <- cbind(contacts,setnames(bait,paste0("bait_",names(bait))),
                  setnames(partner,paste0("pif_",names(partner))))
print(contacts[,.N,by=bait_chrom])
saveRDS(contacts,file.path(out,"p7_contacts.rds"))
cat(sprintf("Saved %d interactions, including %d marked, in %s/p7_contacts.rds\n",
            nrow(contacts),sum(contacts$active),out))
