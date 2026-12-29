# 45_acquisition/section_45o_calibration.R
# After calibrating normal endpoints, how much genotype contrast remains?
# Unit: 500 bp locus weighted within an age trajectory, measured in a
# held-out sex and control half with its corresponding mutant pool.
# Inputs: 45a counts, 45b pool roles and 45n matching definitions.
# Outputs: 45_acquisition/calibration/*.rds, tables/calibration_models.tsv,
# calibrated{,_splits,_support}.tsv and calibrated_omissions.rds.
# Working directory: research/R
# Rscript 45_acquisition/section_45o_calibration.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/calibration.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
folder <- "45_acquisition/calibration"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
Sys.setenv(JOBLIB_MULTIPROCESSING="0",OMP_NUM_THREADS="1")
pools <- read.delim(file.path(tables,"libraries.tsv"))
modes <- c("quadratic","trees")
definitions <- list(raw=c("screen_adult","screen_hmc","abs_screen","n"),
   adult=c("pred_total","pred_hmc","abs_screen","n"),both=c("pred_total","pred_hmc","pred_span","n"),
   sequence=c("pred_total","pred_hmc","pred_span","n","gc","visible"),
   fine=c("pred_total","pred_hmc","pred_span"))
tiles <- bind_rows(lapply(autosomes,primary_500))

# 1. For split 11, the two first controls per age define the screen.
# Hold out females for measurement and use the complementary male controls
# for calibration. Check actual sample IDs before interpreting the result.
roles <- age_roles(1,1,pools)
print(pools[roles$screen, ])
print(pools[roles$test[,1], ])
print(pools[roles$test[c(1,3),2], ])
change <- discovery_shift(tiles,1,1,pools)
first <- which(abs(change)>=20)[1]
print(tiles[first,c("chrom","start","n","total0","total2","total8","total10")])

# 2. Predict three control percentages for each site from the discovery
# pair and sequence context. Fit on other chromosomes. Only after prediction
# compare against the control that was kept out of calibration.
calibrate <- function(job) {
  early <- job$early
  late <- job$late
  sex <- job$sex
  label <- c("F","M")[sex]
  mode <- job$mode
  roles <- age_roles(early,late,pools)
  screen <- discovery_shift(tiles,early,late,pools)
  keep <- which(abs(screen)>=20)
  x <- tiles[keep, ]
  z <- age_variables(x,early,late,pools)
  stopifnot(all(z$screen==screen[keep]))
  arm <- ifelse(z$screen<0,2L,1L)
  chromosome <- match(x$chrom,autosomes)
  assignment <- calibration_pools(x,roles,sex)
  features <- calibration_variables(x,z,roles$screen)
  predicted <- predict_controls(features,assignment$response,chromosome,mode)
  outcomes <- calibration_outcomes(x,z,assignment,predicted)
  meta <- data.frame(early,late,held_sex=label,cal_early=assignment$fit[1]-1L,
    cal_adult=assignment$fit[2]-1L,test_early=assignment$measured[1]-1L,test_adult=assignment$measured[3]-1L,
    row.names=NULL)
  truth <- as.matrix(outcomes[c("total_adult_ctrl","hmc_adult_ctrl","total_P12_ctrl")])
  naive <- as.matrix(z[c("screen_adult","screen_hmc","screen_early")])
  mse <- colMeans((truth-predicted)^2)
  model_check <- data.frame(meta,mode,measurement=colnames(predicted),
       naive_mse=colMeans((truth-naive)^2),calib_mse=mse,
       score=1-mse/colMeans(sweep(truth,2,colMeans(truth))^2),row.names=NULL)
  saveRDS(data.frame(x[c("chrom","start","n","wide")],arm,predicted,fold=(chromosome-1L)%%5),
          file.path(folder,paste0(early,late,"_",label,"_",mode,".rds")))

  # 3. Fine matching uses 2.5-point bins. The matching weights are
  # recalculated after omitting each chromosome, keeping predictions fixed.
  estimates <- diagnostics <- list()
  for (name in names(definitions)) {
    if (mode=="trees" && name=="raw") next
    stratum <- calibration_bins(outcomes,definitions[[name]],if (name=="fine") 2.5 else 5)
    result <- weighted_arms(outcomes,arm,stratum,chromosome)
    tag <- data.frame(meta,model=mode,match=name)
    diagnostics[[name]] <- data.frame(tag,result$support,row.names=NULL)
    sides <- result$means
    sides$loss_minus_gain <- sides$loss-sides$gain
    estimates[[name]] <- bind_rows(lapply(names(sides),function(side)
      data.frame(tag,arm=side,omitted=rownames(sides[[side]]),sides[[side]],row.names=NULL)))
  }
  cat(early,late,label,mode,nrow(x),"eligible tails, total error",mse[1],"\n")
  list(estimates=bind_rows(estimates),support=bind_rows(diagnostics),models=model_check)
}
jobs <- expand.grid(mode=modes,sex=1:2,late=1:2,early=1:2,stringsAsFactors=FALSE)
results <- parallel::mclapply(seq_len(nrow(jobs)),function(i) calibrate(jobs[i, ]),
                              mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(results[[bad[1]]])}

# 4. Average the eight assignments. The interval is genomic sensitivity,
# conditional on these measured pools and these calibration models.
estimates <- bind_rows(lapply(results,"[[","estimates"))
support <- bind_rows(lapply(results,"[[","support"))
checks <- bind_rows(lapply(results,"[[","models"))
splits <- estimates %>% filter(omitted=="none") %>% select(-omitted)
measures <- names(estimates)[12:ncol(estimates)]
stopifnot(measures[1]=="n")
groups <- split(estimates,paste(estimates$model,estimates$match,estimates$arm))
summaries <- lapply(groups,function(x) {
  by_pool <- split(x[measures],paste(x$early,x$late,x$held_sex))
  stopifnot(length(by_pool)==8L,all(vapply(by_pool,nrow,0L)==20L))
  means <- Reduce("+",lapply(by_pool,as.matrix))/8
  full <- do.call(rbind,lapply(by_pool,function(y) as.matrix(y)[1,,drop=FALSE]))
  data.frame(x[1,c("model","match","arm")],genomic_interval(means),
             min_split=apply(full,2,min),max_split=apply(full,2,max),row.names=NULL)
})
calibrated <- bind_rows(summaries)
print(filter(calibrated,match=="fine",arm=="loss_minus_gain",
             measure %in% c("total_normal","total_adult_ctrl","total_adult","total_interaction")))
saveRDS(estimates,file.path(tables,"calibrated_omissions.rds"))
write_precise(splits,file.path(tables,"calibrated_splits.tsv"))
write_precise(support,file.path(tables,"calibrated_support.tsv"))
write_precise(checks,file.path(tables,"calibration_models.tsv"))
write_precise(calibrated,file.path(tables,"calibrated.tsv"))
cat("Prediction checks and matched populations in",tables,"\n")
