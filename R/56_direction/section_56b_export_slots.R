# 56_direction/section_56b_export_slots.R
# Which strand calls belong to each requested dyad?
# Unit: one paired strand slot per target and library. Optional upstream step.
# Inputs: 56a request and eight full methylKit files (on Expanse).
# Outputs: 56_direction/local_export/<sample>.bin and library_records.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56b_export_slots.R

source("56_direction/methylkit_slots.R")
tables <- "56_direction/tables"
source_dir <- Sys.getenv("BAP1_METHYLKIT","/expanse/lustre/projects/csd940/zalibhai/emseq/em-seq_output/methylDackelExtracts")
destination <- Sys.getenv("BAP1_SLOT_OUTPUT","56_direction/local_export")
panel <- jsonlite::read_json(file.path(tables,"panel.json"),simplifyVector=TRUE)
sites <- read.delim(file.path(tables,"sites.tsv.gz"))
stopifnot(panel$assembly=="mm10",panel$sites==nrow(sites),
          digest::digest(file=file.path(tables,"sites.tsv.gz"),algo="sha256")==panel$sha256)

# 1. For the first dyad, observe that the plus call sits one base
# before the minus call. The full files are outside the EC2 input set.
targets <- slot_keys(sites)
print(head(targets))
if (!dir.exists(source_dir)) {
  cat("Full methylKit files unavailable here. Use the delivered archive in 57a.\n")
} else {
  # 2. Require the exact advertised inputs and a fresh destination.
  # Missing slots stay empty, even when the other strand has coverage.
  paths <- library_files(source_dir,panel$libraries)
  dir.create(destination,recursive=TRUE,showWarnings=FALSE)
  output <- file.path(destination,paste0(panel$libraries$sample,".bin"))
  log <- file.path(destination,"library_records.tsv")
  if (any(file.exists(c(output,log)))) stop("Choose a new BAP1_SLOT_OUTPUT directory")
  records <- list()
  for (i in seq_along(paths)) {
    calls <- methylkit_slots(paths[i],targets,panel$libraries[i, ])
    writeBin(calls$bytes,output[i])
    records[[i]] <- calls$meta
    print(calls$meta[c("sample","panel_forward","panel_reverse","panel_paired","control_matches")])
  }
  manifest <- dplyr::bind_rows(records)
  write_precise(manifest,log)
  if (!all(manifest$control_matches)) stop("Review control hashes in ",log)
  cat("Saved strand bytes for",nrow(manifest),"libraries in",destination,"\n")
}
