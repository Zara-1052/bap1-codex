# 29_marker/historical/section_29m08a_first_readouts.R
# Historical only. What did the 150 bp calls and unresolved-base model imply?
# Unit    One tested region or one library, within a supported comparison.
# Inputs  29m03 provisional peaks, 29m05a weights, 29m07 raw density matrices.
# Outputs 29_marker/historical/marker_calls_* and marker_initial_*.
#         The optional 'all' rerun also evaluates H2AK119ub in marker_all_*.
# From research/R in mariner_env run
# Rscript 29_marker/historical/section_29m08a_first_readouts.R

library(data.table)
setDTthreads(1L)
source("29_marker/whole_density.R")
out <- "29_marker/historical"
d <- fread("29_marker/tables/marker_harmonized.tsv.gz",na.strings="NA")
weights <- fread(file.path(out,"marker_calls_weights.tsv.gz"))
support <- fread(file.path(out,"marker_calls_support.tsv"))
draws <- as.matrix(fread("29_marker/tables/chromosome_draws.tsv.gz"))
stage <- match.arg(Sys.getenv("BAP1_MARKER_SET","initial"),c("initial","all"))
source_dir <- if (stage=="initial") "29_marker/tables" else "29_marker/extension"
profiles <- readRDS(file.path(source_dir,"whole_profiles.rds"))
prefix <- file.path(out,paste0("marker_",stage,"_"))

# 29m08a.1  Apply the historical support rule to the first event comparison ----
# The 150 bp definition lacks both later masks. Its weights retain
# unresolved regions where the optimizer found a solution. Four failed
# comparisons of losses have no estimable effects in this version.
if (stage=="initial") {
  calls <- marker_summary(d,weights,support,draws)
  print(calls$rates[first=="gain" & other=="other" & population=="all" &
        measure=="same_ac_mut_any",.(method,events_first,events_other,ratio,ratio_low,ratio_high)])
  write_precise(calls$rates,file.path(out,"marker_calls_rates.tsv"))
  write_precise(calls$means,file.path(out,"marker_calls_means.tsv"))
  write_precise(calls$examples,file.path(out,"marker_calls_examples.tsv"))
}

# 29m08a.2  Reapply the earlier adjustment to exactly the same densities ----
# The eligible intervals for the per-assay ranks do not change. The
# selected and weighted rows in the subsequent comparisons can change.
density <- summarize_density(d,profiles)
measurements <- add_density(d,density,stage=="all")
summary_tables <- marker_summary(measurements,weights,support,draws)
results <- abundance_contrasts(d,profiles,weights,support,draws)
write_precise(summary_tables$rates,paste0(prefix,"rates.tsv"))
write_precise(summary_tables$means,paste0(prefix,"means.tsv"))
write_precise(summary_tables$examples,paste0(prefix,"examples.tsv"))
write_precise(results$libraries,paste0(prefix,"libraries.tsv.gz"))
write_precise(results$effects,paste0(prefix,"effects.tsv"))
cat("Saved",nrow(results$effects),"preliminary abundance estimates in",out,"\n")
