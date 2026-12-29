# 26_background/section_26o2_zero_changes.R
# Can the sign of a difference between estimators be a rounding artifact?
# Unit: a pair or collection date measured under the two boundary rules.
# Inputs: 26l strata, 26o native-R contrasts and the NumPy log2 primitive.
# Outputs: tables/compartment/comparisons/logarithm_changes.tsv and the
# library counts of the affected subgroup.
# Working directory: research/R
# Rscript 26_background/section_26o2_zero_changes.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("26_background/domain_contrasts.R")
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"comparisons")
study <- readRDS(file.path(root,"strata.rds"))
printed <- fread(file.path(out,"b_spec_comparison_wide.tsv"))
units <- historical_units(study$libraries,requested="half",all_marks=FALSE)
map <- fread(file.path(out,"collection_keys.tsv"))
np <- reticulate::import("numpy",convert=FALSE)
original_log2 <- function(x) as.numeric(reticulate::py_to_r(np$log2(x)))

# 26o2.1  Recompute both weighted effects with the archived logarithm ----
# The 26o calculation uses ordinary R log2. Change just this primitive
# and keep the counts, groups, weights and estimator in R.
initial <- match_cells(study,"qu","old_dist",exclude_gaps=TRUE)
replica <- match_cells(study,"qu","original")
estimate <- function(cells) {
  paired <- within_strata(cells,units,pseudo=.5,minimum=0L,omit_zeros=TRUE,
                          denominator="with_pc",log_method=original_log2)
  y <- estimate_grid(paired,FALSE)[weights=="territory"]
  y[side=="pooled",side:="all"]
  joined <- merge(y,map,by=c("assay","unit"))
  joined[,.(mark,age,unit=reported,side,value)]
}
initial_values <- estimate(initial)
replica_values <- estimate(replica)
paired_keys <- c("mark","age","unit","side")
combined <- merge(initial_values,replica_values,by=paired_keys,suffixes=c("_initial","_replica"))
both <- merge(combined,printed[,.(mark,age,unit,side,diff_replica_opus)],by=paired_keys)
both[,historical_log2:=value_replica-value_initial]
both[,changed_sign:=sign(diff_replica_opus)!=sign(historical_log2)]
print(both[changed_sign==TRUE])
write_precise(both,file.path(out,"logarithm_changes.tsv"))

# 26o2.2  Locate the first library where the denominator changes ----
# This pair's domain and quiet counts are the same under both rules.
# Algebraically the library depth cancels from log(D/t) − log(Q/t).
# Taking a ratio before logging makes that cancellation exact here.
design <- units[assay=="ring1b_adult" & unit=="pair2_260810"]
diagnostic <- rbindlist(list(initial=initial,replica=replica),idcol="region_rule")
diagnostic <- merge(diagnostic[q<=2L],design,by="id")
diagnostic[,`:=`(log_D=log2((D+.5)/with_pc),log_Q=log2((Q+.5)/with_pc),
           old_D=original_log2((D+.5)/with_pc),old_Q=original_log2((Q+.5)/with_pc),
           direct=log2((D+.5)/(Q+.5)))]
diagnostic[,`:=`(native=log_D-log_Q,old=old_D-old_Q)]
print(diagnostic[q==2L & dist==">500kb" & genotype=="ctrl",.(region_rule,with_pc,D,Q,native,old,direct)],digits=18)
write_precise(diagnostic,file.path(out,"logarithm_cells.tsv"))
cat("Saved logarithm and denominator diagnostics in",out,"\n")
