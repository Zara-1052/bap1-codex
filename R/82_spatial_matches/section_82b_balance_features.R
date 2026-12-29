# 82_spatial_matches/section_82b_balance_features.R
# How similar were the regulatory elements before considering the mutant DNA response?
# Unit: one acetylation peak within a DNA calibration half and a chromatin date allocation.
# Inputs: 81d DNA and 81e chromatin at the same sites, 82a rotations and 80m selections.
# Outputs: 82_spatial_matches/inputs/{signal_<zone>,bands_<fold>,full_<fold>}.rds
# and tables/{first_model.tsv.gz,feature_ranges.tsv}
# Working directory: research/R
# Rscript 82_spatial_matches/section_82b_balance_features.R

suppressPackageStartupMessages(library(dplyr))
source("82_spatial_matches/response_design.R")
dir.create(match_inputs,showWarnings=FALSE)
data.table::setDTthreads(1L)
r <- read_panel_map()
masks <- panel_masks()
meta <- band_libraries()
rotations <- read_rotations()
s <- screen_calls()
elements <- which(r$panel=="element")
stopifnot(identical(r$row,masks$row),all(r$row[elements]==r$ref[elements]),
          identical(elements,seq_along(elements)))

# 1. A per-peak log control and a log genotype change enter some
# models. Normalize each library before averaging, with offsets on
# their measurement scales. Keep adult dates separate too.
signals <- list()
for (zone in main_bands) {
  m <- panel_marks(zone)
  stopifnot(identical(m$row,r$row))
  raw <- element_signals(m,meta,elements)
  signals[[zone]] <- raw
  saveRDS(raw,file.path(match_inputs,paste0("signal_",zone,".rds")))
}
print(head(signals$full[c("row","adult_ac_C","adult_ac_D","adult_ub_C","adult_ub_D")]))
print(rotations[1, ])

# 2. Calibration fold 0 uses the first control in each sex, leaving
# the second control and mutant for evaluating outcomes. The full
# peak alternative has one set of DNA measurements instead of three.
dna <- setNames(lapply(main_bands,panel_dna),main_bands)
ranges <- list()
for (mask in c("main","full")) {
  use <- which(masks[[mask]])
  mark <- lapply(signals,function(x) x[use, ])
  measured <- lapply(dna,function(x) x[use, ])
  stopifnot(all(vapply(mark,function(d) identical(d$row,r$row[use]),TRUE)))
  for (fold in 0:1) {
    fixed <- normal_features(r[use, ],mark,measured,fold,mask=="full")
    stopifnot(all(is.finite(as.matrix(fixed))),!anyDuplicated(names(fixed)))
    name <- paste0(if (mask=="full") "full" else "bands","_",fold)
    ranges[[name]] <- data.frame(mask,fold,term=names(fixed),min=vapply(fixed,min,0.0),
                                max=vapply(fixed,max,0.0),row.names=NULL)
    saveRDS(data.frame(row=r$row[use],fixed),file.path(match_inputs,paste0(name,".rds")))
  }
}
write_precise(bind_rows(ranges),file.path(match_tables,"feature_ranges.tsv"))

# 3. Only control levels on calibration dates are added here. Keep the
# test-date values in a separate table for evaluating balance and contrast.
inputs <- balance_inputs("main")
rotation <- rotations[1, ]
peaks <- selected_peaks(s,inputs$row,"group",rotation$split)
dynamic <- date_features(rotation,inputs$mark)
model <- cbind(inputs$fixed[[1]],dynamic$controls)[peaks$index, ]
held <- dynamic$diagnostics[peaks$index, ]
print(table(peaks$group))
print(head(data.frame(peaks,model[c("coreaT","coreaH","full_ub","full_ac")],
                       held[c("full_ub_D","full_ac_D")])))
write_precise(data.frame(peaks[c("row","group")],model),file.path(match_tables,"first_model.tsv.gz"))
cat(nrow(model),"peaks and",ncol(model),"balance terms in the first comparison\n")
