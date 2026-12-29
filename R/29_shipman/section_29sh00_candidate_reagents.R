# 29_shipman/section_29sh00_candidate_reagents.R
# Which deposited depletion samples identify the same H3K36me3 product?
# Unit    one retained GEO sample record and its supplemental file status
# Inputs  three individual sample records and corresponding complete GEO series descriptions
# Outputs candidate conditions, product identifiers and availability of a coverage track
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh00_candidate_reagents.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
ids <- c("GSM5599911","GSM3772686","GSM7791151")

# 29sh00.1  Compare product, organism and preparation before selecting a test ----
# The product number alone does not imply an identical lot or assay.
# Preserve the alternatives from the original search, including a
# record with no supplementary signal file. Read the full series text
# separately to check which experiment each sample came from.
candidates <- list()
for (id in ids) {
  path <- file.path(archive,paste0(id,".txt"))
  entry <- readLines(path,warn=FALSE)
  title <- field(entry,"title")
  antibody <- sub("^.*chip antibody: ","",grep("^!Sample_characteristics_ch1 = chip antibody: ",entry,value=TRUE))
  series <- field(entry,"series_id")
  source <- field(entry,"supplementary_file_1")
  all <- geo_samples(file.path(series_dir,paste0(series,"_gsm.txt")))
  same <- which(vapply(all,function(z) field(z,"geo_accession")==id,TRUE))
  stopifnot(length(same)==1L,field(entry,"geo_accession")==id,length(antibody)==1L)
  profile <- all[[same]]
  if (field(profile,"title")!=title || field(profile,"supplementary_file_1")!=source)
    stop("Different deposition under ",id)
  # One record lists both fly and mouse. Keep both annotations.
  species <- sub("^!Sample_organism_ch1 = ","",grep("^!Sample_organism_ch1 = ",entry,value=TRUE))
  stopifnot("Mus musculus" %in% species)
  candidates[[id]] <- data.table(gsm=id,series,title,organism=paste(species,collapse=" | "),antibody,
      active_motif_61101=grepl("Active Motif",antibody) & grepl("61101",antibody),
      processed=source!="NONE",cpm=endsWith(source,".cpm.bw"),source,sha256=fingerprint(path))
}
register <- rbindlist(candidates)
print(register[,.(gsm,series,title,active_motif_61101,processed,cpm)])
write_precise(register,file.path(out,"candidate_reagents.tsv"))
cat("Saved the three screened product records in",out,"\n")
