# Regenerate the comparator for retired asymmetry intermediates from
# the reference scripts, original measurements and the 02b signal grid.
# The 21b, c and h outputs being tested never supply comparator values.
source("shared/formats.R")
restore_root <- Sys.getenv("BAP1_ARM_REPLAY")
if (!nzchar(restore_root)) stop("Set BAP1_ARM_REPLAY as in 21_variant/REPLAY.md")
replayed <- file.path(restore_root,"products","effects")
arm_proof <- file.path("verification/chromatin/restored_arms",Sys.getenv("BAP1_ARM_RUN","run1"))
dir.create(arm_proof,recursive=TRUE,showWarnings=FALSE)

# Keep all original, pre-retirement field reports separate.
compare_arms <- function(...) compare_tables(...,directory=arm_proof)
reference_source <- function() {
  reticulate::import_from_path("replay_21_reference","verification/chromatin",convert=FALSE)
}
reference_panel <- function(chr,stage) {
  comparator <- reference_source()
  result <- comparator$replay(chr,stage)
  record <- reticulate::py_to_r(result[[1L]])
  record$exact <- with(record,sha256==expected_sha256 & bytes==expected_bytes)
  fwrite(record,file.path(arm_proof,paste0("receipt_",stage,"_",chr,".tsv")),sep="\t")
  if(!all(record$exact)) {
    print(record[!record$exact,])
    stop("Regenerated chromosome does not match the archived manifest")
  }
  versions <- unlist(reticulate::py_to_r(comparator$program_versions))
  table <- data.frame(source=names(versions),sha256=unname(versions))
  manifest <- file.path(arm_proof,"programs.tsv")
  if (file.exists(manifest)) {
    prior <- read.delim(manifest)
    stopifnot(identical(prior,table))
  } else {
    fwrite(table,manifest,sep="\t")
  }
  cat("Verified original",paste(record$stage,collapse=" and "),"bytes for",chr,"\n")
  reticulate::py_to_r(result[[0L]])
}
