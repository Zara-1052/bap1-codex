# 55_regulatory/section_55a_control_predictions.R
# Do windows with different chromatin responses start with similar normal DNA?
# Unit: a disjoint mm10 autosomal 500 bp window in a particular pool assignment.
# Inputs: 45ae full panel, 01a evoC sample order.
# Outputs: 55_regulatory/tables/gain_quadratic_*.rds and calibration and prediction TSVs.
# Working directory: research/R
# Rscript 55_regulatory/section_55a_control_predictions.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/normal_profiles.R")
tables <- "55_regulatory/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
direction <- "gain"
method <- "quadratic"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pools <- dna_pools()
windows <- regulatory_grid()
assignments <- data.frame(sex_folds,direction)

# 1. Retain all windows passing this particular age screen. A majority
# vote would remove variable loci before measuring their uncertainty.
# Chromatin nomination uses the central kb. A log2 rise must exceed 0.5.
for (key in c("k4","ring","atac")) {
  increase <- windows[[paste0(key,"_pool")]]>=10 & windows[[paste0(key,"_d")]]>.5
  stopifnot(all(increase==windows[[paste0("flag_",key)]]))
}
stopifnot(with(windows,all(flag_ac_loss==(ac_pool>=10 & ac_d< -0.5)) &
               all(flag_both==(flag_k4 & flag_ring))))
first <- filter(windows,gain11)
print(count(first,flag_both,flag_ac_loss))
roles <- age_roles(1,1,pools)
print(pools[roles$screen, ])
print(roles$test)
means <- screen_profiles(first,roles$screen)
print(head(cbind(first[c("site","chrom","start","n")],means)))

# 2. Fit the expected control levels on four chromosome groups and
# predict on the fifth. The predictor uses no mutant DNA. It can learn
# separate measurement errors for each of the four chromatin flags.
calibrate_assignment <- function(i) {
  meta <- assignments[i, ]
  name <- screen_name(meta,method)
  t <- windows[windows[[paste0(direction,meta$early,meta$adult)]], ]
  roles <- age_roles(meta$early,meta$adult,pools)
  sex <- match(meta$test_sex,c("F","M"))
  evaluation <- roles$test[,sex]
  training <- roles$test[c(1,3),3L-sex]
  stopifnot(!anyDuplicated(c(roles$screen,evaluation,training)))
  screen <- screen_profiles(t,roles$screen)
  span <- screen$screen_adult-screen$screen_p12
  stopifnot(if (direction=="gain") all(span>=20) else all(span<= -20))
  prediction <- control_regression(t,screen,training,method)
  coordinates <- t[c("site","chrom","start")]
  saveRDS(cbind(coordinates,prediction),file.path(tables,paste0(name,".rds")))

  # 3. Compare predictions with entirely held-out controls in each
  # disjoint group. Negative fitted percentages are kept for diagnosis.
  y <- held_sex_measurements(t,meta$early,meta$adult,meta$test_sex,pools)
  observed <- y[c("total_P12_ctrl","total_adult_ctrl","hmc_P12_ctrl","hmc_adult_ctrl")]
  opposite <- held_sex_measurements(t,meta$early,meta$adult,c("F","M")[3L-sex],pools)
  for (k in c("total_adult","total_P12","total_interaction")) {
    difference <- (y[[k]]+opposite[[k]])/2-t[[paste0(k,meta$early,meta$adult)]]
    stopifnot(max(abs(difference))<1e-6)
  }
  groups <- with(t,list(all=rep(TRUE,nrow(t)),both_only=flag_both & !flag_ac_loss,
                        ac_only=flag_ac_loss & !flag_both))
  diagnostics <- list()
  for (j in seq_along(normal_levels)) for (group in names(groups)) {
    ix <- which(groups[[group]])
    if (!length(ix)) next
    actual <- observed[[j]][ix]
    old <- screen[[screen_levels[j]]][ix]
    fit <- prediction[ix,j]
    diagnostics[[length(diagnostics)+1L]] <- data.frame(name,target=normal_levels[j],group,n=length(ix),
        observed=mean(actual),screen=mean(old),calibrated=mean(fit),
        mse_unadjusted=mean((old-actual)^2),mse_adjusted=mean((fit-actual)^2),
        min_prediction=min(fit),max_prediction=max(fit))
  }
  ids <- data.frame(name,selection=paste(roles$screen-1L,collapse=","),
           calibration_early=training[1]-1L,calibration_adult=training[2]-1L,
           held_early=evaluation[1]-1L,held_adult=evaluation[3]-1L,sex=meta$test_sex,n=nrow(t))
  cat(name,nrow(t),"windows\n")
  list(ids=ids,quality=bind_rows(diagnostics))
}
results <- parallel::mclapply(seq_len(nrow(assignments)),calibrate_assignment,
                              mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(results[[bad[1]]])
calibration <- bind_rows(lapply(results,"[[","ids"))
prediction <- bind_rows(lapply(results,"[[","quality"))
print(calibration)
print(head(prediction))
write_precise(calibration,file.path(tables,paste0("calibration_",direction,"_",method,".tsv")))
write_precise(prediction,file.path(tables,paste0("prediction_",direction,"_",method,".tsv")))
cat("Saved control predictions and error estimates in",tables,"\n")
