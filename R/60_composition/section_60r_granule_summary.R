# 60_composition/section_60r_granule_summary.R
# How sensitive is inferred granule DNA mass to the marker definition?
# Unit    One library-specific composition estimate and a paired difference in pp
# Inputs  60n constrained fits in both chemical releases
# Outputs 60_composition/tables/granule_fit_{sum,mod}.tsv
# From research/R in cleave run   Rscript 60_composition/section_60r_granule_summary.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/panel_scores.R")
out <- "60_composition/tables"

# 60r.1  Add granule subdivisions before comparing the ten fits
# The first plotting attempt assumed a single Granule coefficient in
# every model. The regional and group variants have several instead.
for (kind in c("sum","mod")) {
  fit <- read.delim(file.path(out,paste0("mixture_weights_",kind,".tsv")))
  labels <- sort(unique(fit$spec),method = "radix")
  estimates <- matrix(NA_real_,length(labels),8,dimnames = list(labels,pool_labels))
  for (name in labels) {
    rows <- fit[fit$spec == name, ]
    rows <- rows[match(pool_labels,rows$library), ]
    stopifnot(identical(rows$library,pool_labels))
    fields <- switch(name,region = granule_regions,group = granule_groups,"Granule")
    if (length(fields) > 1L) stopifnot(all(is.na(rows$Granule)))
    estimates[name, ] <- 100*rowSums(rows[fields])
  }
  # 60r.2  Evaluate the marker-selection effect in the same library
  # This direct contrast uses the covariance between the two inferred
  # weights in each pool, including in the four paired genotype effects.
  estimates <- rbind(estimates,all_minus_masked = estimates["all_tiles", ]-estimates["primary", ])
  differences <- genotype_summary(data.frame(spec = rownames(estimates)),estimates)
  print(differences[c("spec","control","mutant","delta","lo","hi")])
  readr::write_tsv(differences,file.path(out,paste0("granule_fit_",kind,".tsv")),num_threads = 1)
}
cat("Saved all granule estimates and the direct marker-choice comparison to",out,"\n")
