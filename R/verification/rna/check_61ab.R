# From research/R in mariner_env after replay_61ab.py   Rscript verification/rna/check_61ab.R
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/paired_constraints.R")
source("61_state_mixture/explicit_mixtures.R")
baseline <- read_npz("verification/rna/61ab_inputs.npz")
profiles <- read61("distant_profiles.rds")
inputs <- read61("model_inputs.rds")
matched <- read61("heldout_inputs.rds")
checks <- list()
for (arm in c("F","M")) {
  data <- witness_data(arm,profiles,inputs,matched)
  for (key in c("a","b","lab","effect","se")) {
    label <- paste0(arm,"_",key)
    x <- if (key %in% names(data)) data[[key]] else data$observed[[key]]
    y <- baseline[[label]]
    stopifnot(identical(dim(x),dim(y)))
    checks[[label]] <- compare_sheet(data.frame(value=as.vector(x)),data.frame(value=as.vector(y)),
                                      label,atol=0,rtol=0)
  }
}
write_checks(do.call(rbind,checks),"verification/rna/61ab_design.tsv")
files <- c("witness_trials.tsv","witness_weights.tsv","witness_predictions.tsv")
write_checks(do.call(rbind,lapply(files,check61,fitted=TRUE)),"verification/rna/61ab.tsv")
