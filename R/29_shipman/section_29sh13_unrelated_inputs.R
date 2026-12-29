# 29_shipman/section_29sh13_unrelated_inputs.R
# Do unrelated brain input libraries also distinguish the same depleted-cell windows?
# Unit    one intergenic 10 kb bin and each of eleven independent input files
# Inputs  29f01–02 GEO labels and tile products, 29sh03 grid and the retained Mätlik input NPZ files
# Outputs eleven 10 kb input profiles, center eligibility and a median-scaled recovery measure
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh13_unrelated_inputs.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
source("29_shipman/nearby_recovery.R")
panel <- readRDS(file.path(out,"deposited.rds"))
registry <- fread("29_reference/tables/matlik_manifest.tsv",colClasses=list(character="reps"))
files <- fread("29_reference/tables/chip_tiles.tsv",colClasses=list(character="reps"))
inputs <- registry[role=="input"]
stopifnot(nrow(inputs)==11L,!anyDuplicated(inputs$gsm))
print(inputs[,.(gsm,age,title,reps)])

# 29sh13.1  Use one observation per physical input file ----
# A shared input used by multiple published IP comparisons is counted
# once. The public tracks were deposited at 1 kb resolution. Average
# consecutive groups of ten, leaving the terminal incomplete 10 kb out.
values <- checks <- list()
for (i in seq_len(nrow(inputs))) {
  id <- inputs$gsm[i]
  path <- file.path(chip_archive,paste0(id,".npz"))
  proof <- files[gsm==id]
  stopifnot(nrow(proof)==1L,proof$product_sha==fingerprint(path))
  raw <- read_npz(path,autos)
  observed <- numeric(nrow(panel$grid))
  errors <- list()
  for (chr in autos) {
    index <- which(panel$grid$chrom==chr)
    stopifnot(length(raw[[chr]])==ceiling(bp[[chr]]/1000),
              all(panel$grid$start[index]==(seq_along(index)-1L)*10000L))
    ten <- matrix(raw[[chr]][seq_len(length(index)*10L)],ncol=10L,byrow=TRUE)
    observed[index] <- small_mean(ten)
    errors[[chr]] <- data.table(gsm=id,chrom=chr,windows=length(index),
              max_precision_shift=max(abs(observed[index]-rowMeans(ten))))
  }
  values[[id]] <- observed
  checks[[id]] <- rbindlist(errors)
}
brain <- do.call(cbind,values)
stopifnot(all(is.finite(brain)),all(brain>=0),identical(colnames(brain),inputs$gsm))
saveRDS(brain,file.path(out,"brain_inputs.rds"))
write_precise(rbindlist(checks),file.path(out,"brain_precision.tsv"))
write_precise(inputs,file.path(out,"brain_source_libraries.tsv"))

# 29sh13.2  Scale each input within the actual intergenic population ----
# A union of eleven inputs from another tissue is a diagnostic for
# DNA recovery. It cannot stand in for the depleted cell line's input.
# Divide by each input median before taking the mean across libraries.
index <- which(panel$grid$valid & panel$grid$intergenic_far)
center <- brain[index,,drop=FALSE]
medians <- float32(apply(center,2L,median))
stopifnot(all(medians>0))
scaled <- float32(sweep(center,2L,medians,"/"))
visibility <- small_mean(scaled)
print(quantile(visibility,c(.1,.2,.4,.6,.8,.9)))
measure <- cbind(panel$grid[index,.(row0,chrom,start,end)],visibility=visibility,as.data.table(center))
write_precise(measure,file.path(out,"brain_visibility.tsv.gz"))
write_precise(data.table(gsm=inputs$gsm,median=medians),file.path(out,"brain_medians.tsv"))
cat("Saved",length(index),"eligible intergenic bins and their raw input measurements in",out,"\n")
