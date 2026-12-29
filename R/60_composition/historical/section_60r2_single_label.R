# 60_composition/historical/section_60r2_single_label.R
# Why did the original marker figure stop when the reference labels changed?
# Unit    One attempted granule proportion per model and DNA library
# Inputs  60n marker estimates and 60r corrected class sums, original typed release
# Outputs 60_composition/historical/granule_label_failure.tsv
# From research/R in cleave run   Rscript 60_composition/historical/section_60r2_single_label.R

source("60_composition/panel_scores.R")
tables <- "60_composition/tables"
weights <- read.delim(file.path(tables,"mixture_weights_sum.tsv"))
current <- read.delim(file.path(tables,"granule_fit_sum.tsv"))
original <- weights[c("spec","library")]
original$single_label <- 100*weights$Granule
original$corrected <- as.matrix(current[pool_labels])[cbind(match(original$spec,current$spec),
                                                            match(original$library,pool_labels))]
# 60r2.1  Restore the single-label assumption before the finite-input check
# The old code attempted to summarize all ten specifications at once.
attempt <- matrix(original$single_label,ncol = 8L,byrow = TRUE)
message <- tryCatch({genotype_summary(data.frame(spec = unique(weights$spec)),attempt)
                      "Completed"},error = function(e) conditionMessage(e))
print(message)
stopifnot(message != "Completed",all(is.na(original$single_label) == (original$spec %in% c("region","group"))),
          all(is.finite(original$corrected)),
          all(original$single_label == original$corrected,na.rm = TRUE))
print(table(original$spec,is.na(original$single_label)))
readr::write_tsv(original,"60_composition/historical/granule_label_failure.tsv",num_threads = 1)
cat("Reconstructed the initial stop,",sum(is.na(original$single_label)),"missing weights recovered in 60r\n")
