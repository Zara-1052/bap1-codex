# 68_response/section_68nb06_chromosome_prediction.R
# Do the signed strand measurements predict Bap1 effects on unseen chromosomes?
# Unit: held-out variance explained in percentage points, by outcome and baseline.
# Inputs: 68nb02 primary and strict matrices.
# Outputs: tables/phenotype_predict.tsv.gz, prediction_errors.rds and fold_assignments.tsv.
# Working directory: research/R
# Rscript 68_response/section_68nb06_chromosome_prediction.R

suppressPackageStartupMessages(library(dplyr))
source("68_response/held_out_predictions.R")
data.table::setDTthreads(1L)
input <- readRDS(response_file("phenotype","moments.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
folds <- data.frame(chrom=autosomes,test_fold=chromosome_fold)
print(folds)
write_precise(folds,file.path(response_tables,"fold_assignments.tsv"))

# 1. In each 500 bp window, predict how far a CpG lies from its
# window mean. The primary quality comparison controls for sequence,
# laboratory and public chemistry, and technical measurements. The
# alternative screen model excludes the public levels and quality.
predict_group <- function(group) {
  summaries <- errors <- list()
  for (version in c("primary","strict")) {
    data <- panel_products(input,version,group)
    models <- if (version=="primary") c("quality","screen") else "quality"
    for (model in models) {
      controls <- response_controls(version,model)
      sets <- if (model=="quality") list(mean=alignment,shift=negative) else list(mean=alignment)
      for (sample in names(sets)) {
        projected <- lapply(data$products,screen_prediction,controls=controls,exposure=sets[[sample]])
        scores <- prediction_report(projected)
        meta <- data.frame(data$support,model,sample)
        identifier <- paste(version,group,model,sample,sep=":")
        summaries[[identifier]] <- data.frame(scores,meta[rep(1,nrow(scores)),],row.names=NULL)
        errors[[identifier]] <- projected
      }
    }
  }
  cat(group,length(summaries),"paired prediction panels\n")
  list(summary=bind_rows(summaries),errors=errors)
}

# 2. Repeat after shifting the sequence predictor by 21 bases and
# after restricting sites. Complete-word fits have no prediction
# branch because their fixed effects use the entire sample.
results <- parallel::mclapply(response_sets,predict_group,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(response_sets[bad[1]]," ",results[[bad[1]]])
measured <- bind_rows(lapply(results,"[[","summary"))
errors <- unlist(lapply(results,"[[","errors"),recursive=FALSE)
print(measured %>% filter(group %in% c("gain_both","loss_ac_loss"),outcome=="total_adult",
                  model_score=="increment") %>% select(version,group,model,sample,value,lo,hi))
write_precise(measured,file.path(response_tables,"phenotype_predict.tsv.gz"))
saveRDS(errors,file.path(response_tables,"prediction_errors.rds"))
cat("Saved",nrow(measured),"prediction results in",response_tables,"\n")
