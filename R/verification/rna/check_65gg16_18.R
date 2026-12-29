# Rscript verification/rna/check_65gg16_18.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
ref <- "verification/rna/iterations/gst/gene_models"
recount <- "verification/rna/iterations/gst/raw_consensus"
checks <- arrays <- list()
# The six ATAC assignment variants start from three raw March BEDs.
# Compare the first path to the reconstructed end-to-end branch.
consensus <- read4("atac_baseline_consensus.tsv.gz",recount)
bed <- read.delim(file.path(assay_root,"peaks/atac_seq/consensus_control.bed"),
        header=FALSE,col.names=c("chr","start","end"))
checks$inputs <- compare_sheet(consensus[names(bed)],bed,"65gg16 control consensus")
for (file in c("atac_baseline_links.tsv.gz","atac_baseline_counts.tsv.gz",
               "atac_baseline_versions.tsv","baseline_extract.tsv.gz",
               "predictor_eligibility.tsv.gz","predictor_counts.tsv",
               "feature23.tsv.gz","feature24.tsv.gz","predictor_ties.tsv","audit_auc.tsv","split_ties.tsv")) {
  checks[[file]] <- compare_audit(paste(file,"linked"),query_genes(file),
                                 reference=read4(file,recount),tol=0)
}
# Reconstruct the display-only chromatin annotation independently with
# the 65p04 whole-gene state assignments. It was not a model predictor.
states <- read_panel_file("dmr_states.rds")
for (a in c("23","24")) {
  data <- query_genes(paste0("feature",a,".tsv.gz"))
  lab <- if (a=="23") read_lab("baseline_hmc_predictor_all_genes.tsv") else read_lab("dnmt3a_feature_matrix.tsv")
  marks <- if (a=="23") states$gene_hmc else states$gene_mc
  index <- match(data$gene,marks$gene)
  stopifnot(!anyNA(index),all(marks$chr[index]==data$chr),all(marks$start[index]==data$start),
            all(marks$end[index]==data$end))
  data$chromatin_state <- marks$chromatin_state[index]
  checks[[a]] <- compare_audit(paste("section",a,"all features"),data,by="gene",
               reference=lab,tol=1e-10,hits="dmr_qvalue")
  file <- paste0("section",a,"_model_reproduction.tsv")
  checks[[file]] <- compare_audit(file,tol=1e-12)
}
fits <- query_genes("predictor_fits.rds")
historic <- query_genes("audit_predictions.rds")
for (name in names(fits)) {
  d <- fits[[name]]$audit
  old <- historic[[name]]
  observed <- read4(paste0(name,"_fit.tsv.gz"),ref)
  design <- read_npy(file.path(ref,paste0(name,"_matrix.npy")))
  beta <- read_npy(file.path(ref,paste0(name,"_beta.npy")))
  arrays[[name]] <- rbind(part4(paste(name,"gene"),d$gene,observed$gene),
      part4(paste(name,"target"),d$target,observed$target),
      part4(paste(name,"matrix"),d$design,design,1e-12),
      part4(paste(name,"native GLM"),as.numeric(d$coefficients),beta,1e-8,sign_test=TRUE),
      part4(paste(name,"prior IRLS"),old$fit$coefficients,beta,1e-8,sign_test=TRUE),
      part4(paste(name,"linear"),old$fit$linear,observed$linear,1e-8,sign_test=TRUE),
      part4(paste(name,"probability"),old$fit$probability,observed$fitted,1e-8,cut=.5))
}
summary <- query_genes("predictor_ties.tsv")
h <- read_lab("baseline_hmc_model_comparison.tsv")
m <- read_lab("dnmt3a_model_comparison.tsv")[c(2,3,4,1),]
fields <- c("aic","auc","auc_ci_lower","auc_ci_upper","mcfadden_r2")
lab <- rbind(h[fields],m[fields])
score <- query_genes("audit_auc.tsv")
stopifnot(identical(score$model,summary$model))
pairs <- data.frame(summary[c("section","model","n")],lab,summary[fields],
              native_standardized=summary$audit_auc,audit=score$AUC)
names(pairs)[4:13] <- c(paste0("lab_",fields),paste0("raw_R_",fields))
pairs$change_native_auc <- pairs$raw_R_auc-pairs$lab_auc
pairs$change_audit_auc <- pairs$audit-pairs$lab_auc
pairs$original_failed_1e8 <- abs(pairs$change_audit_auc)>=1e-8
pairs$passed_later_1e5 <- abs(pairs$change_audit_auc)<1e-5
write_precise(pairs,file.path(gst_checks,"65gg18_lab.tsv"))
print(pairs[c("model","change_native_auc","change_audit_auc","original_failed_1e8","passed_later_1e5")])
# Do not silently widen 1e-8. Leave failed raw-laboratory diagnostics
# apart from agreement against the audited feature export.
lab_check <- compare_sheet(summary[fields],lab,"pre-export R versus lab",atol=1e-8,rtol=1e-8)
write_precise(lab_check,file.path(gst_checks,"65gg18_pre_export.tsv"))
finish_gst(checks,"g16_18")
finish_arrays(arrays,"g16_18_models")
