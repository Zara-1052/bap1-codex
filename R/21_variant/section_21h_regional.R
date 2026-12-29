# 21_variant/section_21h_regional.R
# Which fixed-grid model inputs change when the 25 kb RNA or PC1 layer changes?
# Unit: a pair of adjacent windows at least 25 kb wide on each side.
# Inputs: fixed 21h eligibility and measurements, 34 RNA counts and 03 PC1.
# Outputs: copy of previous broad grid, revised BAP1_ARM_DIR/grid files
# and a list of every affected field in tables/grid/regional_changes.tsv.gz.
# Working directory: research/R
# Rscript 21_variant/section_21h_regional.R
# Optional targeted repeat. The current 21h main script already uses 34.

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/grid_windows.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
out <- "21_variant/tables"
previous <- tempfile("before_regional_",tmpdir=arm_dir)
dir.create(previous)
rna_dir <- Sys.getenv("BAP1_RNA_25KB","34_regional/tables")
rna <- fread(file.path(rna_dir,"rna_bin_counts.tsv.gz"))
library_sizes <- fread(file.path(rna_dir,"rna_bin_libraries.tsv"))
pc <- fread("03_regions/tables/adult_pc1.tsv.gz")
cat("Preserving the previous 25–400 kb rows in",previous,"\n")

# 21h.i  Return to the exact same eligible pairs ----
# Only replace the RNA and compartment columns. This preserves all other
# outcomes and every eligibility decision made from the DNA data.
changes <- list()
for (chr in chromosomes_mm10) {
  eligible <- fread(file.path(out,"grid",paste0(chr,"_eligibility.tsv.gz")))
  inputs <- broad_inputs(chr,2L*nrow(eligible[arm_kb==25L]),rna,library_sizes,pc)
  for (w in grid_widths[grid_widths>=25L]) {
    rows <- eligible[arm_kb==w]
    file <- grid_file(arm_dir,chr,w)
    stopifnot(file.copy(file,file.path(previous,basename(file))))
    measured <- readRDS(file)
    setDT(measured)
    stopifnot(all(measured$start==rows$start[rows$eligible]))
    updated <- broad_responses(inputs,w,nrow(rows),rows$eligible)
    for (key in names(updated)) {
      a <- measured[[key]]
      b <- single_precision(updated[[key]])
      index <- which(xor(is.na(a),is.na(b)) | a != b)
      if (length(index)) {
        changes[[paste(chr,w,key)]] <- data.table(chrom=chr,arm_kb=w,start=measured$start[index],
                                                 field=key,before=a[index],after=b[index])
      }
      set(measured,j=key,value=b)
    }
    saveRDS(measured,file)
  }
  cat(chr,"RNA and PC1 updated\n")
}

# 21h.ii  Report agreement or changed values without redefining the sample ----
combined <- rbindlist(lapply(file.path(out,"grid",paste0(chromosomes_mm10,"_counts.tsv.gz")),fread))
fwrite(combined,file.path(out,"grid_n.tsv"),sep="\t")
if (length(changes)) {
  updated <- rbindlist(changes)
  print(updated[,.(changed=.N,max_abs=max(abs(after-before),na.rm=TRUE)),by=field])
  destination <- file.path(out,"grid","regional_changes.tsv.gz")
  if (file.exists(destination)) destination <- tempfile("regional_changes_",tmpdir=file.path(out,"grid"),fileext=".tsv.gz")
  write_precise(updated,destination)
} else cat("All replacement fields were identical\n")
