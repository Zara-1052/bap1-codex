# verification/chromatin/prepare_54b_sources.R
# Freeze the file catalogues used to identify the reference assays in 54b01.
# Run from research/R on EC2 to rebuild the two metadata extracts.
# Rscript verification/chromatin/prepare_54b_sources.R
source("54_enzyme_controls/enzyme_inputs.R")
copies <- file.path(control_work, "scratch/strand_biology")
out <- "54_biochemical_review/inputs"
dir.create(out, showWarnings=FALSE, recursive=TRUE)
expected <- c(
  rav_dvn.json = "2689f1b544d1e4b41df2c9306d3625bc3a1400e709d13b8be19d9720d1032da5",
  darus_3334.json = "0bb801647313825d4b8267273b05043895f0565bdcdc5dd71cc12f6ed1ab3526",
  darus_2993.json = "618958be553ab3a68fd69e27584f85f97d5e7cbc09964220b751c7ad3847167a",
  wgbslist.txt = "1b87753a80a84b637fa85c5f1b39fbd6886da60f2870585eff78a25debda8339")
observed <- vapply(file.path(copies, names(expected)), sha, "")
print(observed)
stopifnot(all(expected == observed))

# Keep the entire file universe. Only identification, size and checksum
# fields are needed. No article text, private requests or credentials.
catalogue <- function(file) {
  response <- jsonlite::read_json(file.path(copies,file))
  stopifnot(response$status == "OK")
  x <- response$data$latestVersion
  dplyr::bind_rows(lapply(x$files, function(entry) {
    f <- entry$dataFile
    data.frame(archive=file, accession=x$datasetPersistentId,
               release=paste(x$versionNumber, x$versionMinorNumber, sep="."),
               licence=if (file=="rav_dvn.json") x$license$rightsIdentifier else x$license$name,
               id=f$id, label=entry$label, filename=f$filename,
               bytes=f$filesize, type=f$checksum$type, value=f$checksum$value)
  }))
}
files <- dplyr::bind_rows(lapply(names(expected)[1:3], catalogue))
print(table(files$accession))
stopifnot(!anyDuplicated(files$id), nrow(files)==271L)
write_precise(files, file.path(out,"file_catalogues.tsv"))
wgbs <- read.delim(file.path(copies,"wgbslist.txt"), check.names=FALSE, quote="", comment.char="")
print(table(wgbs[[1]]))
write_precise(wgbs, file.path(out,"wgbslist.tsv"))
cat("Saved public metadata fields in",out,"\n")
