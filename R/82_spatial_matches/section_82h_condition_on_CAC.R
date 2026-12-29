# 82_spatial_matches/section_82h_condition_on_CAC.R
# Does matching the local CAC response remove the broader difference in modified CG?
# Unit: one of the four chromatin groups under one held date and DNA assignment.
# Inputs: 82a–d design and entropy-balance functions, 81d CAC values, 82g estimates.
# Outputs: 82_spatial_matches/tables/{cac_weights.rds,cac_balance.tsv.gz,
# cac_balanced_effects.tsv.gz,cac_comparison.tsv}
# Working directory: research/R
# Rscript 82_spatial_matches/section_82h_condition_on_CAC.R

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
})
source("82_spatial_matches/fit_responses.R")
source("82_spatial_matches/matched_dna.R")
source("82_spatial_matches/spatial_contrasts.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
panel <- read_panel_map()
design <- balance_inputs("main")
rotations <- read_rotations()
s <- screen_calls()
reference <- data.table::fread(file.path(match_tables,"effects.tsv.gz"),data.table=FALSE,nThread=1L)
ridge <- .003

# 1. This sensitivity analysis arose after inspecting the CAC profiles.
# Keep a control-only adjustment separate from adjustment using mutant
# changes. The latter can condition on a consequence of Bap1 loss.
features <- list()
for (zone in c("core","mid","outer")) {
  x <- panel_dna(zone)
  i <- match(design$row,x$row)
  control <- x$CAC_ctrl[i]
  change <- x$CAC_mut[i]-control
  features[paste0(zone,c("_base","_base2","_delta","_delta2"))] <-
      list(control,control^2,change,change^2)
}
features <- as.data.frame(features)
stopifnot(all(is.finite(as.matrix(features))))
models <- list(baseline=grep("base",names(features),value=TRUE),response=names(features))
print(models)
print(head(features))

# 2. Fit all four groups again within each original date rotation.
# Keep support measures and test dates at the same sites as the DNA.
fit_one <- function(i) {
  fold <- (i-1L)%/%nrow(rotations)
  rot <- (i-1L)%%nrow(rotations)
  r <- rotations[rot+1L, ]
  selected <- selected_peaks(s,design$row,"group",r$split)
  date <- date_features(r,design$mark)
  x <- cbind(design$fixed[[fold+1L]],date$controls)
  result <- lapply(names(models),function(model) {
    id <- data.frame(mask="main",spec="group",model,rot,fold)
    covariates <- cbind(x,features[models[[model]]])
    out <- summarize_match(id,selected,covariates,date$diagnostics,ridge)
    out$checks <- out$checks %>% select(-iterations) %>%
      rename(max_weight=peak_weight,worst=max_mismatch)
    out
  })
  cat("CAC calibration fold",fold,"rotation",rot,"\n")
  result
}
# Start Python only inside each worker, after constructing the R inputs.
parts <- parallel::mclapply(seq_len(nrow(rotations)*2L),fit_one,mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
fits <- unlist(parts,recursive=FALSE,use.names=FALSE)
w <- bind_rows(lapply(fits,"[[","w"))
checks <- bind_rows(lapply(fits,"[[","checks"))
print(checks %>% group_by(model,group) %>%
   summarise(effective=mean(ess),least=min(ess),maximum_gap=max(worst),.groups="drop"))
saveRDS(w,file.path(match_tables,"cac_weights.rds"))
write_precise(checks,file.path(match_tables,"cac_balance.tsv.gz"))

# 3. Compare these estimates with the original four-group control model.
# Do similar CAC changes at 1–2 kb imply similar modified CG changes?
profiles <- measure_panel(panel,w,FALSE,main_bands)
effects <- compare_all(profiles)
focus <- bind_rows(effects,filter(reference,mask=="main",spec=="group",model=="control")) %>%
   filter(zone %in% c("core","mid","outer"),outcome %in% c("adult_T","adult_share","CAC","CAC_ctrl"),
          comparison %in% c("U_vs_neither","both_vs_A","A_vs_neither","both_vs_U"))
print(focus %>% filter(zone=="mid",comparison=="U_vs_neither") %>%
          select(model,outcome,effect,genome_lo,genome_hi))
write_precise(effects,file.path(match_tables,"cac_balanced_effects.tsv.gz"))
write_precise(focus,file.path(match_tables,"cac_comparison.tsv"))
cat(nrow(effects),"post hoc sensitivity results saved in",match_tables,"\n")
