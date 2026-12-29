# Verification for 29r. Original source files and isolated numerical
# traces stay outside both scientific implementations.
source("verification/rna/panel_checks.R")
source("shared/precision.R")
tables <- "29_within_rna/tables"
historical <- "29_within_rna/historical"
within_replay <- "verification/rna/iterations/29_within"
raw_source <- "../investigations/polycomb/results"
within_file <- function(label) {
  zipped <- label %in% c("parts","units","blocks","weights","samples","genes","annotation","restriction_samples","influence_genes",
                         "sense","opposite","no_clip_or_insertion","overlap")
  paste0("within_rna_",label,if (zipped) ".tsv.gz" else ".tsv")
}
within_check <- function(label,folder,where=raw_source,stamp=basename(folder)) {
  file <- within_file(label)
  x <- read_panel_check(file.path(folder,file))
  y <- read_panel_check(file.path(where,file))
  # The original C++ executable and command are checked separately
  # in check_29r01_r03.R. They do not describe the new R BAM pass.
  if (label %in% c("leakage","validation")) {
    stopifnot(setequal(setdiff(names(y),names(x)),c("command","binary")))
    y <- y[names(x)]
  }
  # Allow 1e-12 for input weights. Weighted reductions, count ratios
  # and t endpoints accumulate numerical differences over thousands
  # of rows. Allow 1e-9 absolute + 1e-10 relative in summary fields.
  weight <- label=="weights"
  compare_sheet(x,y,paste(stamp,label,sep="/"),atol=if (weight) 1e-12 else 1e-9,rtol=1e-10,
     exact=c("n_negative","n_positive","rank","block","split","n","n_genes","n_blocks"),
     signed=c("local_difference","estimate","low","high","chr_low","chr_high","welch_low","welch_high",
              "chr_lo","chr_hi","contrast","shift","contribution","ratio","min_cross","max_cross",
              "median_gene_difference"))
}
within_hash <- function(x)
  digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE)
