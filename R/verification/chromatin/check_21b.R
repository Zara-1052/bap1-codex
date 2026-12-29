# Rscript verification/chromatin/check_21b.R from research/R
# Exact sequence composition, row order, CpG support, DNA values and keys.
# The retained signal was stored as a 32-bit float after a double cumulative
# sum. Allow two single-precision units around 1 and two relative units for
# a long-double versus double prefix sum and an adjacent rounding boundary.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("verification/chromatin/arm_reference.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_arms"))
out <- "21_variant/tables"
ref <- "../investigations/asymmetry/results"
small <- Sys.getenv("BAP1_ARM_CHROM")
chromosomes <- if (nzchar(small)) strsplit(small,",",fixed=TRUE)[[1L]] else paste0("chr",1:19)
compare_arms("21b_centers", file.path(out,"centers.tsv.gz"), file.path(ref,"centers.tsv.gz"), "id")
signals <- fread("../manifests/chromatin_tracks.tsv")[role == "primary",track]
for (chrom in chromosomes) {
  f <- paste0(chrom,".parquet")
  x <- read_parquet(file.path(arm_dir,f))
  y <- reference_panel(chrom,"arms")
  stopifnot(nrow(x) == nrow(y), setequal(names(x),names(y)),
            !anyDuplicated(x[c("id","band","side")]))
  fields <- rbindlist(lapply(names(x), function(field) {
    a <- x[[field]]
    b <- y[[field]]
    mismatched <- xor(is.na(a), is.na(b))
    different <- which(!is.na(a) & !is.na(b) & a != b)
    maximum <- 0
    limit <- if (field %in% signals) 2 * 2^(-23) else 0
    if (length(different)) {
      i <- different
      if (is.numeric(a)) {
        error <- abs(a[i] - b[i])
        maximum <- max(error)
        mismatched[i] <- error > limit * (1 + abs(b[i]))
      } else mismatched[i] <- TRUE
    }
    if (any(mismatched)) {
      idx <- which(mismatched)[1]
      print(x[idx, c("chrom","id","band","side",field)])
      print(y[idx, c("chrom","id","band","side",field)])
    }
    data.table(chrom = chrom, field, n = length(a), missing = sum(is.na(a)),
               different = length(different), beyond = sum(mismatched), max_error = maximum, atol_rtol = limit)
  }))
  cat(chrom, nrow(x), "windows,", sum(fields$different), "unequal values,",
      sum(fields$beyond), "beyond tolerance, max", max(fields$max_error), "\n")
  fwrite(fields, file.path(arm_proof,paste0("21b_",chrom,".tsv")), sep = "\t")
  if (any(fields$beyond > 0)) stop("Check arm measurements on ", chrom)
  rm(x,y)
  gc()
}
if (!nzchar(small))
  compare_arms("21b_support", file.path(out,"support.tsv"), file.path(ref,"support.tsv"), c("reference","band"))
if (nzchar(small) && "chr19" %in% chromosomes && file.exists(file.path(out,"support.tsv")))
  compare_arms("21b_support", file.path(out,"support.tsv"), file.path(ref,"support.tsv"), c("reference","band"))
