# From research/R run   Rscript verification/rna/check_16_stages.R
# Inspect original stage records. Verify every original file digest and
# distinguish unchanged coverage inherited from a prior snapshot.
ref <- "../investigations/perturbation_rna/results"
out <- "16_external_rna/stages"
sha <- function(path) digest::digest(file = path,algo = "sha256")
stages <- c("fans_provisional","fans_confirmed","TRAP_KD")
observations <- list()
for (stage in stages) {
  marker <- jsonlite::fromJSON(file.path(ref,paste0(stage,"_analysis_complete.json")))
  stopifnot(marker$snapshot == file.path("stages",stage))
  membership <- read.delim(file.path(out,stage,"public_alignment_qc.tsv"))
  runs <- if (stage == "TRAP_KD") membership$run_accession[membership$assay == "TRAP_KD"] else membership$run_accession
  stopifnot(identical(sort(runs,method = "radix"),marker$libraries))
  expected <- unlist(jsonlite::fromJSON(file.path(ref,marker$snapshot,"sha256.json")))
  computed <- vapply(file.path(ref,marker$snapshot,names(expected)),sha,character(1),USE.NAMES = FALSE)
  required <- c(unlist(marker$result_sha256),public_contrast_membership.tsv = marker$membership_sha256)
  stopifnot(all(expected[names(required)] == required))
  current <- file.path(ref,names(expected))
  same <- rep(NA,length(expected))
  present <- file.exists(current)
  same[present] <- vapply(current[present],sha,character(1),USE.NAMES = FALSE) == computed[present]
  observations[[stage]] <- data.frame(stage,file = names(expected),required = names(expected) %in% names(required),
    expected = unname(expected),computed,same_as_current = same,stringsAsFactors = FALSE)
  cat(stage,length(runs),"stage accessions,",length(expected),"original file digests\n")
}
audit <- do.call(rbind,observations)
write.table(audit,"verification/rna/16_stages.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
print(table(audit$stage,audit$same_as_current,useNA = "ifany"))
stopifnot(all(audit$expected == audit$computed))
