# 29_regions/section_29i02_input_provenance.R
# Do two nearly identical P7 input profiles have the same submission or the same amount of data?
# Unit    a BioSample, experiment and each original SRA file in the closest input pair
# Inputs  29i01 strongest correlation, GSE223485 and GSE329815 sample text and retained shared_input.xml
# Outputs 29_regions/tables/ experimental identities, original file checksums, total spots and bases
# From research/R in mariner_env run
# Rscript 29_regions/section_29i02_input_provenance.R

library(data.table)
library(xml2)
setDTthreads(1L)
source("29_regions/tile_sources.R")
out <- regional_root
closest <- fread(file.path(out,"regional_input_agreement.tsv"))[order(-rho_diff)][1L]
sources <- c(file.path(source_dir,"GSE223485_gsm.txt"),file.path(series_dir,"GSE329815_gsm.txt"))
xml <- file.path(chip_archive,"shared_input.xml")
ids <- c(closest$first,closest$second)

# 29i02.1  Follow the two selected tracks back to deposited sample entries ----
# The local coverage patterns agree almost exactly. Check the SRA
# and BioSample relationships of these particular samples before
# deciding whether independent measurements are plausible.
registry <- function(path,gsm) {
  groups <- geo_samples(path)
  same <- vapply(groups,function(z) z[1L]==paste0("^SAMPLE = ",gsm),TRUE)
  if (sum(same)!=1L) stop("No unique GEO entry for ",gsm)
  records <- groups[[which(same)]]
  experiment <- sub(".*term=(SRX[0-9]+).*","\\1",grep("^!Sample_relation = SRA:",records,value=TRUE))
  biosample <- sub(".*/(SAMN[0-9]+).*","\\1",grep("^!Sample_relation = BioSample:",records,value=TRUE))
  stopifnot(length(experiment)==1L,length(biosample)==1L)
  data.table(gsm=gsm,title=field(records,"title"),experiment=experiment,biosample=biosample)
}
study_key <- rbindlist(Map(registry,sources,ids))
print(study_key)
packages <- xml_find_all(read_xml(xml),".//EXPERIMENT_PACKAGE")
stopifnot(length(packages)==nrow(study_key))

# 29i02.2  Use the original files for the identity check ----
# Different accession and filename labels can refer to data with
# identical run-level totals. Retain individual files before pooling.
rows <- list()
for (entry in packages) {
  code <- xml_attr(xml_find_first(entry,"./EXPERIMENT"),"accession")
  meta <- study_key[experiment==code]
  stopifnot(nrow(meta)==1L)
  runs <- xml_find_all(entry,".//RUN")
  for (run in runs) {
    raw <- xml_find_all(run,".//SRAFile[@supertype='Original']")
    details <- data.table(run=xml_attr(run,"accession"),spots=as.numeric(xml_attr(run,"total_spots")),
        bases=as.numeric(xml_attr(run,"total_bases")),original=xml_attr(raw,"filename"),
        bytes=as.numeric(xml_attr(raw,"size")),md5=xml_attr(raw,"md5"))
    rows[[length(rows)+1L]] <- cbind(meta,details)
  }
}
files <- rbindlist(rows)
stopifnot(uniqueN(files$gsm)==2L,!anyDuplicated(files$original))
totals <- unique(files[,.(gsm,run,spots,bases)])[,.(runs=.N,spots=sum(spots),bases=sum(bases)),by=gsm]
bytes <- files[,.(original_bytes=sum(bytes)),by=gsm]
totals <- merge(totals,bytes,by="gsm",sort=FALSE)
print(files)
print(totals)
cat("Unique spot, base and compressed-size combinations",uniqueN(totals,by=c("spots","bases","original_bytes")),"\n")
write_precise(files,file.path(out,"regional_input_sources.tsv"))
write_precise(totals,file.path(out,"regional_input_totals.tsv"))
paths <- c(sources,xml)
write_precise(data.table(file=paths,sha256=fingerprint(paths)),file.path(out,"regional_source_inputs.tsv"))
cat("Saved public input comparisons in",out,"\n")
