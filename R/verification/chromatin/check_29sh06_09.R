source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_shipman/tables"
archive <- file.path(retained,"assay_controls")

# Verify every accession, spot, drawing digest, measured byte range
# and count. The ENA mate digests exist in the collection log for just
# the first run. Original-FASTQ hashes in SRA concern different files.
runs <- new("read_sources.tsv")
ena <- new("ena_sources.tsv")
registration <- merge(runs,ena,by=c("gsm","title","accession","reads","bases"))
fields <- setdiff(names(old("shipman_read_sources.tsv")),c("md51","md52"))
compare_tables("29sh_runs",registration[,..fields],old("shipman_read_sources.tsv")[,..fields],"accession")
evidence <- new("ena_hashes.tsv")
earliest <- old("shipman_read_sources.tsv")[1L]
stopifnot(identical(evidence$md5,c(earliest$md51,earliest$md52)),
          all(evidence$bytes==c(earliest$size1,earliest$size2)))
locations <- new("archive_files.tsv")
stopifnot(nrow(locations[type=="Original"])==12L,uniqueN(locations$accession)==6L)
draws <- new("spot_draws.tsv")
for (i in seq_len(nrow(draws))) {
  sample <- draws[i]
  ids <- readRDS(file.path(out,"draws",paste0(sample$accession,".rds")))
  mask <- raw(sample$reads)
  mask[ids] <- as.raw(1)
  original <- jsonlite::fromJSON(file.path(archive,paste0(sample$accession,"_draw.json")))
  stopifnot(!is.unsorted(ids,strictly=TRUE),length(ids)==1500000L,
      digest::digest(mask,algo="sha256",serialize=FALSE)==original$mask_sha)
}
print(draws[,.(accession,selected,fraction,route,ena_sra_checked,full_received)])
counts <- new("mappings.tsv")
compare_tables("29sh_mappings",counts[reference=="hard",!"reference"],old("shipman_mappings.tsv"),"accession")
for (label in c("original_ranges","alignment_checks","full_verification")) {
  file <- paste0("depletion_subset_",label,".tsv")
  id <- c("accession",switch(label,original_ranges="first",alignment_checks="offset",full_verification=NULL))
  compare_tables(paste0("29sh_",label),new(file),old(file),id)
}
blocks <- new("mapped_blocks.tsv")
log <- new("archive_attempts.tsv")
print(log[confirmed==FALSE,.(log,accession,status,stage)])
stopifnot(nrow(log)==57L,sum(!log$confirmed)==6L,nrow(blocks)==24L,
          all(abs(blocks$percent_aligned-blocks$printed_percent)<=.0050000001))
match_total <- blocks[,.(n=sum(total),q=sum(proper)),by=.(accession,reference)]
joined <- merge(match_total,counts,by=c("accession","reference"))
stopifnot(nrow(joined)==9L,all(joined$n==joined$all_pairs & joined$q==joined$proper))
r <- new("depletion_subset_alignment_checks.tsv")
compare_tables("29sh_alignment_logs",blocks[reference=="full",.(accession,offset,total,proper)],
              r[,.(accession,offset,total=all_pairs,proper)],c("accession","offset"))
print(counts[,.(runs=.N,autosomal=sum(autosomes),mapq30=sum(mapq30)),by=reference])
cat("All observed spot sets and 18 accepted alignment blocks checked. Missing ten ENA mate digests, original reads and three remaining full-index products.\n")
