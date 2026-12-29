# 37_nuclear/section_37w2_early_effects.R
# Are early and age-dependent H2A.Z responses robust to the two assignments?
# Unit  one group comparison by mark, assay scale, age and assignment
# Inputs  37w1 estimates within libraries and three assignment manifests
# Outputs  37_nuclear/identity/{effects,comparisons}.tsv.gz, changes.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37w2_early_effects.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/identity_effects.R")
setDTthreads(1L)
out <- "37_nuclear/identity"
assignments <- readRDS(file.path(out,"assignments.rds"))
files <- c(phenotype = "phenotype.tsv",timing = "timing.tsv.gz",
           strength = "strength.tsv.gz",midpoint = "midpoint.tsv.gz")

# 37w2.1  Align measurements by the physical library identifier
# The early model retains n=4 per group for the exchange, or n=4 controls
# and n=3 mutants for the exclusion. Compare with adult after fitting
# each independent age. The adult tests must be unchanged.
source("37_nuclear/identity_contrasts.R")
models <- comparison <- list()
for (study in names(files)) {
    d <- fread(file.path(out,files[study]))
    fits <- lapply(assignments,function(tracks) fit_libraries(d,tracks))
    fitted <- rbindlist(fits,idcol = "version")
    models[[study]] <- fitted
    original <- fitted[version == "recorded",.(design,mark,age,recorded_delta = delta,
                    recorded_lo = lo,recorded_hi = hi,recorded_p = p,recorded_perm = p_perm)]
    compared <- original[fitted[version != "recorded"],on = c("design","mark","age")]
    compared[, `:=`(estimate_change = delta - recorded_delta,
          sign_change = sign(delta) != sign(recorded_delta),p_change = (p < .05) != (recorded_p < .05),
          permutation_change = (p_perm < .05) != (recorded_perm < .05),
          interval_change = ((lo > 0) != (recorded_lo > 0)) | ((hi < 0) != (recorded_hi < 0)))]
    stopifnot(all(compared[age == "adult",estimate_change] == 0))
    comparison[[study]] <- compared
}

# 37w2.2  Count changes separately by age. A threshold crossing within
# hundreds of overlapping comparisons is a sensitivity, not a new test.
results <- rbindlist(models,idcol = "study",fill = TRUE)
impact <- rbindlist(comparison,idcol = "study",fill = TRUE)
summary <- impact[,.(n = .N,signs = sum(sign_change),p_switches = sum(p_change),
          interval_switches = sum(interval_change),permutation_switches = sum(permutation_change,na.rm = TRUE),
          max_abs = max(abs(estimate_change))),by = .(study,version,mark,age,method)]
print(impact[study == "timing" & panel == "lineage" & regime == "ctrl8_0.15" & score == "timing" &
       stratified_by == "ctrl8" & method == "ratio" & age != "adult",
       .(version,mark,age,recorded_delta,delta,lo,hi,n_ctrl,n_mut,n_perm,p_perm)])
print(summary[,.(n = sum(n),signs = sum(signs),interval_switches = sum(interval_switches)),by = .(version,age)])
write_precise(results,file.path(out,"effects.tsv.gz"))
write_precise(impact,file.path(out,"comparisons.tsv.gz"))
write_precise(summary,file.path(out,"changes.tsv"))
cat("Saved early H2A.Z estimates, direct age differences and uncertainty in",out,"\n")
