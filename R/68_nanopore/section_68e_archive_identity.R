# 68_nanopore/section_68e_archive_identity.R
# How do the processed rows, animal accessions and publication denominators connect?
# Unit: GEO technical library, SRA run, archived file or supplemental table cell.
# Inputs: 68a samples, retained SRA/ENA metadata, archive locality, publication files.
# Outputs: 68_nanopore/tables/{archive,archive_sources,source_files}.tsv, supplement_tables.txt,
# archive_counts.tsv and supplement_tables.rds. Working directory: research/R
# Rscript 68_nanopore/section_68e_archive_identity.R

suppressPackageStartupMessages({library(dplyr);library(xml2)})
source("68_nanopore/nano_inputs.R")
tables <- nano_tables
geo <- read.delim(file.path(tables,"samples.tsv"))
sra <- read.csv(file.path(nano_downloads,"sra_runinfo.csv"))
ena <- read.delim(file.path(nano_downloads,"ena_runs.tsv"))
locality <- jsonlite::read_json(file.path(nano_downloads,"locality.json"),simplifyVector=FALSE)
source_root <- "https://pmc-oa-opendata.s3.amazonaws.com/PMC11830040.1/42003_2025_7681_"
commit <- "e839c8e9f58eb5de98775be7a8f58937332db0aa"
data.table::setDTthreads(1L)

# 1. Each of four GEO records names two experiments for the same animal.
# The first archive check expected 12 runs. Count the additional source
# archive for the commercial reference separately from the mouse data.
records <- list()
for (i in seq_len(nrow(geo))) for (id in c(geo$sra_a[i],geo$sra_b[i])) {
  experiment <- sra[sra$Experiment==id, ]
  run <- ena$run_accession[ena$experiment_accession==id]
  stopifnot(nrow(experiment)==1L,length(run)==1L,experiment$BioSample==geo$biosample[i],experiment$Run==run)
  records[[id]] <- data.frame(run,sample=geo$sample[i])
}
mouse <- bind_rows(records)
commercial <- data.frame(run=sra$Run[sra$TaxID==9606],sample="commercial_reference")
runs <- bind_rows(mouse,commercial)
stopifnot(!anyDuplicated(runs$run),setequal(runs$run,vapply(locality,"[[","","accession")))
print(runs)
archive_counts <- data.frame(mouse=nrow(mouse),commercial=nrow(commercial),
          original_expected=12L,observed=nrow(runs),initial_check_passed=nrow(runs)==12L)
print(archive_counts)
write_precise(archive_counts,file.path(tables,"archive_counts.tsv"))

# 2. A listed file can require restoration in every listed location.
# Keep availability tied to the saved response and its retrieval date.
# This comparison uses no new requests for data or archive headers.
files <- list()
for (item in locality) {
  stopifnot(item$status==200)
  run <- item$accession
  for (entry in item$files) {
    locations <- entry$locality
    restore <- vapply(locations,function(x) isTRUE(x$rehydrationRequired),TRUE)
    files[[length(files)+1L]] <- data.frame(run,sample=runs$sample[match(run,runs$run)],
          file_type=entry$type,name=entry$name,bytes=as.numeric(entry$size),
          archive_md5=entry$md5,locations=length(locations),needs_restore=sum(restore))
  }
}
archive <- bind_rows(files) %>% arrange(sample,run,file_type)
print(archive %>% group_by(file_type,needs_restore) %>% summarise(bytes=sum(bytes),.groups="drop"))
write_precise(archive,file.path(tables,"archive.tsv"))

# 3. Read the supplementary tables directly from the DOCX XML. Preserve
# empty cells and concatenate text fragments in their original cell order.
papers <- lapply(1:5,function(i) {
  name <- paste0("MOESM",i,if (i==1) ".docx" else ".pdf")
  path <- file.path(nano_downloads,name)
  if (i>1) stopifnot(rawToChar(readBin(path,"raw",n=4))=="%PDF")
  hash_input(name,paste0(source_root,sub("[.]","_ESM.",name)))
})
locator <- paste0("https://locate.ncbi.nlm.nih.gov/sdl/2/locality?",paste0("acc=",runs$run,collapse="&"))
papers[[6]] <- hash_input("locality.json",locator)
write_precise(bind_rows(papers),file.path(tables,"archive_sources.tsv"))
document <- function(path) {
  con <- unz(path,"word/document.xml",open="rb")
  on.exit(close(con))
  read_xml(con)
}
doc <- document(file.path(nano_downloads,"MOESM1.docx"))
objects <- xml_find_all(doc,"//*[local-name()='tbl']")
supplement <- lapply(objects,function(table) {
  rows <- xml_find_all(table,"./*[local-name()='tr']")
  lapply(rows,function(row) {
    cells <- xml_find_all(row,"./*[local-name()='tc']")
    vapply(cells,function(cell) {
      words <- xml_find_all(cell,".//*[local-name()='t']")
      paste0(xml_text(words),collapse="")
    },"")
  })
})
names(supplement) <- paste0("S",seq_along(supplement))
as_text <- vapply(names(supplement),function(name) {
  rows <- vapply(supplement[[name]],paste,"",collapse="\t")
  paste(c(name,rows),collapse="\n")
},"")
print(supplement$S2[1:3])
saveRDS(supplement,file.path(tables,"supplement_tables.rds"))
writeBin(charToRaw(paste(as_text,collapse="\n\n")),file.path(tables,"supplement_tables.txt"))

# 4. Distinguish the publication's reported coverage and control totals
# from technical definitions in two Modkit versions. Record versions and
# bytes, without executing any code inside the downloaded material.
items <- c("README.md","data/README.md","AnalysisTools/read_modbed.py","AnalysisTools/bin_gc.py",
           "fig1_methylation_standards.py","fig2_benchmark_modification_comparison.py",
           "figs1_coverage_comparison.py","table_s2_methlyation_statistics.py",
           paste0("data/gc/controls/zymo_wga_unmodified_rep",1:2,".sorted.bedMethyl.percentGC.bed.gcBinned"),
           paste0("data/depth_analysis/nanopore/CBM_",rep(2:3,each=2),"_rep",rep(1:2,2),".masked.coverage"))
origin <- "https://raw.githubusercontent.com/"
base <- paste0(origin,"DominicOH/Analysis-of-nanopore-epigenetic-sequencing/",commit,"/")
inputs <- lapply(items,function(item)
       hash_input(paste0("publication_",gsub("/","_",item),".txt"),paste0(base,item)))
for (version in c("v0.2.4","v0.2.8-rc1")) for (item in c("README.md","book/src/filtering.md")) {
  name <- paste0("modkit_",version,"_",gsub("/","_",item),".txt")
  inputs[[name]] <- hash_input(name,paste0(origin,"nanoporetech/modkit/",version,"/",item))
}
write_precise(bind_rows(inputs),file.path(tables,"source_files.tsv"))
cat("Saved",nrow(archive),"archive rows and",length(supplement),"supplementary tables in",tables,"\n")
