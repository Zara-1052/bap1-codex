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

# Require exact product strings, public source names and file digests.
# Check the embedded launch receipts for the earlier variants of the
# Shipman acquisition code. A digest in an unrelated launch records
# availability of that version, not execution of the acquisition.
study <- "../investigations/polycomb"
records <- readLines(file.path(study,"logs/candidate_ko.log"),warn=FALSE)
items <- new("candidate_reagents.tsv")
for (i in seq_len(nrow(items))) {
  row <- items[i]
  stopifnot(paste(row$sha256,paste0(row$gsm,".txt"),sep="  ") %in% records,
    paste0("!Sample_title = ",row$title) %in% records,
    paste0("!Sample_supplementary_file_1 = ",row$source) %in% records,
    paste0("!Sample_characteristics_ch1 = chip antibody: ",row$antibody) %in% records,
    paste0("!Sample_series_id = ",row$series) %in% records)
}
print(items[,.(gsm,series,organism,active_motif_61101,processed,cpm)])
variant <- function(file,log,program,executed) {
  digest <- digest::digest(file=file.path(study,file),algo="sha256")
  record <- readLines(file.path(study,paste0("logs/",log,".log")),warn=FALSE)
  receipt <- grep(paste0("/",program,"$"),record,value=TRUE)
  stopifnot(any(startsWith(receipt,digest)))
  invoked <- grepl(program,grep("^run ",record,value=TRUE)[1L],fixed=TRUE)
  stopifnot(invoked==executed)
  data.table(file,log,program,digest,invoked)
}
rows <- rbind(
  variant("logs/shipman_input_catalog.py.txt","shipman_ena","shipman_input.py",TRUE),
  variant("logs/shipman_input_serial.py.txt","external_read_1","shipman_input.py",TRUE),
  variant("logs/shipman_parallel_initial.py.txt","chunk_19","shipman_input.py",FALSE),
  variant("code/shipman_input.py","external_read_2","shipman_input.py",TRUE),
  variant("logs/archive_probe.py.txt","archive_probe","shipman_archive.py",TRUE),
  variant("code/shipman_archive.py","archive_verify","shipman_archive.py",TRUE),
  variant("earlier/depletion_offsets/shipman_full.py","depletion_step_28","shipman_full.py",TRUE),
  variant("code/shipman_full.py","depletion_step_29","shipman_full.py",TRUE),
  variant("earlier/shipman_rank/shipman_subset.py","depletion_subsample_verified","shipman_subset.py",TRUE),
  variant("code/shipman_subset.py","depletion_subsample_fixed","shipman_subset.py",TRUE),
  variant("earlier/shipman_controls_float32.py","shipman_controls","shipman_controls.py",TRUE),
  variant("code/shipman_controls.py","shipman_adjusted","shipman_controls.py",TRUE))
print(rows[,.(file,log,invoked)])
write_precise(rows,"verification/chromatin/fields/29sh_versions.tsv")
cat("All three candidate files and the twelve historical version records agree.\n")
