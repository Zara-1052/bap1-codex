# Rscript verification/rna/check_65gg23_25.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
ref <- "verification/rna/iterations/gst/verified_sites"
checks <- arrays <- list()
for (file in c("counts.tsv","sites.tsv.gz","scores.tsv")) {
  target <- audit_data(file,old_gst)
  checks[[file]] <- compare_audit(file,reference=target,tol=if (file=="scores.tsv") 1e-8 else 1e-12,
                  signs=c("delta_pp","fold"))
  checks[[paste0(file,"raw")]] <- compare_audit(paste0(file," source replay"),
            read4(file,ref),reference=target,tol=1e-12)
}
positions <- query_genes("verification_sample.tsv.gz")
positions <- positions[order(positions$draw_order),]
checks$selection <- compare_audit("ordered template and sample",positions,
            reference=read4("sample_order.tsv.gz",ref))
peaks <- as.data.frame(query_genes("gst_validation.rds"))
peaks$artifact <- peaks$artifact_hit
checks$peaks <- compare_audit("all peak IDs and observed changes",peaks,
              reference=read4("tested.tsv.gz",ref),signs=c("Fold","CAC_delta"))
direct <- query_genes("cac_positions.tsv.gz")
stopifnot(!anyDuplicated(direct[c("verification_row","position0")]))
details <- query_genes("held_genome.rds")
predicted <- data.table::as.data.table(query_genes("held_predictions.tsv.gz"))
sample <- as.data.frame(details$measured)
i <- 0L
for (population in c("clean","below_threshold")) {
  d <- if (population=="clean") sample else sample[sample$group=="invariant",]
  for (fit in names(details$models)) {
    i <- i+1L
    tag <- paste(population,fit)
    scores <- predicted[subset==population & model==fit]
    original <- read_npy(file.path(ref,paste0("prediction_",i,".npy")))
    arrays[[tag]] <- rbind(part4(paste(tag,"ordered ID"),scores$verification_row,d$verification_row),
         part4(paste(tag,"prediction"),scores$prediction,original,tol=1e-8,sign_test=TRUE))
    if (fit=="new_CH") {
      expected <- read_npy(file.path(ref,paste0("design_",i,".npy")))
      assignment <- read4(paste0("folds_",i,".tsv.gz"),ref)
      arrays[[population]] <- rbind(
           part4(paste(tag,"model matrix"),as.matrix(d[details$models[[fit]]]),expected,tol=1e-12),
           part4(paste(tag,"response"),d$Fold,assignment$response,tol=1e-12,sign_test=TRUE),
           part4(paste(tag,"source index"),d$verification_row,assignment$row),
           part4(paste(tag,"fold"),d$fold5,assignment$fold))
    }
  }
}
finish_gst(checks,"g23_25")
finish_arrays(arrays,"g23_25_models")
