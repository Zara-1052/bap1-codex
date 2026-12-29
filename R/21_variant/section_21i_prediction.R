# 21_variant/section_21i_prediction.R
# What does each chromatin response add to prediction on other chromosomes?
# Unit: adjacent windows, with a full chromosome withheld from each fit.
# Inputs: 21h fixed windows and 21d chromosome resampling draws.
# Outputs: tables/grid_{correlations,prediction,heldout}, direct QR checks
# and tables/historical counterparts for the earlier number-based split.
# Working directory: research/R
# Rscript 21_variant/section_21i_prediction.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/oriented_effects.R")
source("21_variant/arm_balance.R")
source("21_variant/grid_windows.R")
source("21_variant/grid_models.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
out <- "21_variant/tables"
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
widths <- c(25L,setdiff(grid_widths,25L))
focus <- Sys.getenv("BAP1_GRID_WIDTH")
if (nzchar(focus)) widths <- as.integer(strsplit(focus,",",fixed=TRUE)[[1L]])

# 21i.1  Compare the same window pairs for all four DNA outcomes ----
# Relative 5hmCG needs at least 5% modified CG in every adult pool on
# both sides. From 25 kb onward PC1 is also required. Retain these gates
# even for the smaller models so adding predictors never changes the rows.
grid_rows <- function(w,historical) {
  all <- read_grid(arm_dir,w,historical)
  include <- all$share_ok == 1
  if (w >= 25L) include <- include & all$pc_complete == 1
  d <- all[include]
  stopifnot(!anyDuplicated(d,by=c("chrom","start")), all(d$end - d$start == 2000L*w),
            all(d$start %% (2000L*w) == 0L),uniqueN(d$chrom) == 19L)
  cat(format(Sys.time()),w,"kb:",nrow(d),"of",nrow(all),"pairs for prediction\n")
  d
}

# 21i.2  Read a single fitted comparison before the full grid ----
# Here the Bap1 effects are measured in chromatin half A and DNA batch B.
# Starting-state controls are measured in the other half for each assay.
# Removing H2AK119ub from the full model asks how much unique information
# it contributes after the other marks and broad-scale covariates enter.
example <- grid_rows(25L,FALSE)
design <- grid_design(example,"A","B",extra=regional_terms,adjust=TRUE)
print(colnames(design$design))
predicted <- chromosome_predictions(design)
ub_mc <- predicted[mark=="ub" & target=="mc"]
delta_q2 <- sum(ub_mc$omit_error - ub_mc$full_error) / sum(ub_mc$zero_error)
cat("25 kb H2AK119ub added last for 5mCG:",delta_q2,"\n")
print(head(ub_mc))
rm(example,design,predicted)
gc()

# 21i.3  Withhold one chromosome at a time ----
# First add each mark to the baseline model. Then compare the complete fit
# with that mark removed. A negative increment is possible. Use all four
# combinations of chromatin group and DNA batch. They reuse regions and mice.
partitions <- CJ(chip=c("A","B"),dna=c("A","B"))
for (historical in c(FALSE,TRUE)) {
  destination <- if (historical) file.path(out,"historical") else out
  all_summary <- errors <- correlations <- direct <- list()
  for (w in widths) {
    d <- grid_rows(w,historical)
    extra <- if (w >= 25L) regional_terms else character()
    models <- if (w >= 25L) c("marks","adjusted","regional") else c("marks","adjusted")
    correlations[[as.character(w)]] <- grid_correlations(d,w,extra)
    for (i in seq_len(nrow(partitions))) {
      chip <- partitions$chip[i]
      dna <- partitions$dna[i]
      for (model in models) {
        use <- if (model == "regional") extra else character()
        design <- grid_design(d,chip,dna,extra=use,adjust=model!="marks")
        predictions <- chromosome_predictions(design)
        tag <- data.table(arm_kb=w,chip=chip,dna=dna,model=model)
        key <- paste(w,chip,dna,model)
        all_summary[[key]] <- cbind(tag,summarize_predictions(predictions,nrow(d),draws))
        errors[[key]] <- cbind(tag,predictions)
        if (w %in% c(25L,400L) && chip == "A" && dna == "B")
          direct[[key]] <- cbind(tag,direct_grid_fit(design,predictions))
        rm(design)
      }
    }
    rm(d)
    gc()
  }
  results <- rbindlist(all_summary)
  print(results[arm_kb == 25L & model == "regional" & mark %in% c("ub","ac","atac","z"),
                .(increment=mean(last)),by=.(mark,target)])
  if (!nzchar(focus)) {
    fwrite(results,file.path(destination,"grid_prediction.tsv.gz"),sep="\t")
    fwrite(rbindlist(errors),file.path(destination,"grid_heldout.tsv.gz"),sep="\t")
    fwrite(rbindlist(correlations,fill=TRUE),file.path(destination,"grid_correlations.tsv"),sep="\t",na="NA")
    fwrite(rbindlist(direct),file.path(destination,"grid_direct.tsv"),sep="\t")
  } else {
    fwrite(results,file.path(destination,paste0("grid_",widths[1L],"_inspection.tsv")),sep="\t")
  }
  cat("Saved fixed-grid comparisons in",destination,"\n")
}

# 21i.4  Separate sensitivity to the sequence-run split from the final estimate ----
if (!nzchar(focus)) {
  current <- fread(file.path(out,"grid_prediction.tsv.gz"))
  earlier <- fread(file.path(out,"historical/grid_prediction.tsv.gz"))
  keys <- c("arm_kb","chip","dna","model","mark","target")
  changes <- merge(earlier,current,by=keys,suffixes=c("_number","_run"))
  changes[, shift := last_run - last_number]
  changes[, switched := sign(last_run) != sign(last_number)]
  print(changes[, .(rows=.N,max_abs_change=max(abs(shift)),direction_changes=sum(switched)),by=target])
  fwrite(changes,file.path(out,"grid_changes.tsv.gz"),sep="\t")
}
