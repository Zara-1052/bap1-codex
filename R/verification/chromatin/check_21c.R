# Rscript verification/chromatin/check_21c.R from research/R.
# Match all keys, missingness, counts and labels exactly. Response values
# are stored as single-precision differences of log2 means or DNA averages.
# Allow two 32-bit rounding units in the response and check every split sign.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("21_variant/arm_effects.R")
source("verification/chromatin/arm_reference.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR", tempdir()),"bap1_arms"))
refs <- "../investigations/asymmetry/results"
out <- "21_variant/tables"
compare_arms("21c_dna_order", file.path(out,"dna_order.tsv"), file.path(refs,"dna_order.tsv"), "sample_id")
focus <- Sys.getenv("BAP1_ARM_CHROM")
chroms <- if (nzchar(focus)) strsplit(focus,",",fixed=TRUE)[[1L]] else chromosomes_mm10
identity <- c("chrom","reference","center","id","band")
for (chr in chroms) {
  tables <- unlist(lapply(0:5, function(b) {
    lapply(c("lineage","atac","ub"), function(panel) readRDS(arm_file(arm_dir,chr,panel,b)))
  }),recursive=FALSE)
  observed <- rbindlist(tables)
  number_fields <- grep("^number_", names(observed), value = TRUE)
  updated <- sub("^number_", "", number_fields)
  differences <- rbindlist(lapply(seq_along(updated), function(i) {
    old <- observed[[number_fields[i]]]
    new <- observed[[updated[i]]]
    data.table(chrom = chr, field = updated[i], n = length(old), changed = sum(new != old),
               reversed = sum(new * old < 0), max_abs_change = max(abs(new - old)))
  }))
  fwrite(differences, file.path(arm_proof,paste0("21c_changed_",chr,".tsv")), sep = "\t")
  observed <- select_split(observed)
  expected <- read_parquet(file.path(replayed,paste0(chr,".parquet")))
  stopifnot(nrow(observed) == nrow(expected), setequal(names(observed), names(expected)),
            !anyDuplicated(observed, by = c("id","band")))
  for (k in identity) stopifnot(all(observed[[k]] == expected[[k]]))
  fields <- rbindlist(lapply(setdiff(names(observed), identity), function(k) {
    a <- observed[[k]]
    b <- expected[[k]]
    stopifnot(!anyNA(a), !anyNA(b))
    tol <- if (grepl("^(nref|ncg)_", k)) 0 else 2 * 2^(-23)
    err <- abs(a - b)
    failures <- which(err > tol * (1 + abs(b)))
    if (length(failures)) print(observed[failures[1L], c(identity,k),with=FALSE])
    data.table(field = k, n = length(a), different = sum(err > 0), beyond = length(failures),
               sign_changes = sum(sign(a) != sign(b)), max_error = max(err), atol_rtol = tol)
  }))
  fwrite(fields, file.path(arm_proof,paste0("21c_",chr,".tsv")), sep = "\t")
  cat(chr, nrow(observed), "pairs,", sum(fields$different), "different fields,",
      sum(fields$sign_changes), "sign changes, max", max(fields$max_error), "\n")
  if (any(fields$beyond > 0)) stop("Inspect ",chr)
  rm(observed, expected, tables)
  gc()
}
