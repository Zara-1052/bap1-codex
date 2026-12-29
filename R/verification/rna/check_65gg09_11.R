# Rscript verification/rna/check_65gg09_11.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
checks <- arrays <- list()
ratio <- refit_data("ratio_inputs.tsv.gz")
x <- subset(query_genes("ratio_inputs.tsv.gz"),available)
checks$ratio <- compare_audit("ratio_inputs.tsv.gz",x,reference=ratio,
                 signs=c("mc_diff","hmc_diff","gb_log2fc","mean_fold","log_ratio"))
models <- query_genes("ratio_fits.rds")
for (id in names(models)) {
  fit <- models[[id]]
  parts <- strsplit(id," ",fixed=TRUE)[[1]]
  d <- switch(parts[1],legacy_ratio_finite=subset(ratio,is.finite(log_ratio)),
              canonical_only=subset(ratio,is.finite(log_ratio) & mc_diff>0),
              reverse_only=subset(ratio,is.finite(log_ratio) & mc_diff<0),all_finite=ratio)
  design <- with(d,switch(parts[2],
      ratio=cbind(1,log_ratio),K119ub=cbind(1,gb_log2fc),
      K119ub_plus_ratio=cbind(1,gb_log2fc,log_ratio),
      K119ub_times_ratio=cbind(1,gb_log2fc,log_ratio,gb_log2fc*log_ratio),
      CG_component_deltas=cbind(1,mc_diff,hmc_diff),
      K119ub_plus_CG_component_deltas=cbind(1,gb_log2fc,mc_diff,hmc_diff)))
  arrays[[id]] <- rbind(part4(paste(id,"IDs"),fit$gene,d$gene),
       part4(paste(id,"design"),fit$design,design,1e-12,sign_test=TRUE),
       part4(paste(id,"outcome"),fit$outcome,d$mean_fold,1e-12,sign_test=TRUE))
}
checks$population <- compare_audit("ratio_population.tsv",by=c("population","quadrant"))
checks$statistics <- compare_audit("ratio_model_revisions.tsv",tol=1e-10,signs=c("rho_ratio","rho_K119ub"))
for (file in c("GST_peak_annotation_denominators.tsv","GST_no_mC_candidate_gain_peaks_CAC.tsv.gz",
               "GST_no_mC_candidate_CAC_summary.tsv")) {
  reference <- audit_data(file)
  if ("Fold_noncg" %in% names(reference)) {
    # These columns were float32 in the source Parquet. Its pandas TSV
    # stores the shortest decimal round trip to that same representation.
    fields <- c("Fold","adult_mCG_diff","adult_hCG_diff")
    source <- read_parquet("../investigations/noncg/results/GST401_inputs.parquet",
                           c("chr","start","end",fields))
    key_id <- function(d) paste(d$chr,d$start,d$end)
    i <- match(key_id(reference),key_id(source))
    actual <- query_genes(file)
    for (field in fields) {
      k <- if (field=="Fold") "Fold_noncg" else field
      text <- reference[[k]]
      reference[[k]] <- readBin(writeBin(text,raw(),size=4L),numeric(),length(text),size=4L)
      arrays[[k]] <- rbind(part4(paste(k,"text to original binary"),reference[[k]],source[[field]][i]),
                           part4(paste(k,"independently regenerated"),actual[[k]],source[[field]][i]))
    }
  }
  checks[[file]] <- compare_audit(file,reference=reference,
               signs=c("Fold_archive","Fold_noncg","CAC_delta","CA_delta"))
}
for (file in c("age_count_denominators.tsv","age_exact_common.tsv.gz","age_status_exact_joint.tsv",
               "age_legacy_overlap_pairs.tsv.gz","age_paired_fold_sensitivity.tsv"))
  checks[[file]] <- compare_audit(file,signs=c("c_age","m_age","median_paired_log2_difference"),
               hits=c("FDR_ctrl","FDR_mut"),tol=1e-10)
# In addition to the original marginal comparison, compare each
# paired result in control source order and all unrounded p/q values.
lab <- read_lab("77_shared_peak_fold_comparison.tsv")
pairs <- query_genes("age_legacy_overlap_pairs.tsv.gz")
a <- pairs[order(pairs$ctrl_row),]
arrays$lab <- rbind(part4("77 control",a$c_age,lab$ctrl_fold,1e-10,sign_test=TRUE),
                    part4("77 mutant",a$m_age,lab$mut_fold,1e-10,sign_test=TRUE))
for (g in c("ctrl","mut")) {
  p <- paste0("MeCP2_",g,"_adultvsyoung_diffbind_results.txt")
  files <- c(file.path(downstream,"peaks",p),table_file(paste0("age",g)))
  hashes <- vapply(files,digest::digest,character(1),file=TRUE,algo="sha256")
  print(hashes)
  stopifnot(length(unique(hashes))==1L)
  lab <- read_results(paste0("age",g))
  current <- read_gst(paste0("release_age",g,".rds"))$report
  arrays[[g]] <- rbind(part4(paste(g,"keys"),peak_key(current),peak_key(lab)),
    part4(paste(g,"age Fold"),current$Fold,lab$Fold,1e-8,sign_test=TRUE),
    tails(paste(g,"age FDR"),current$FDR,lab$FDR))
}
finish_gst(checks,"g09_11")
finish_arrays(arrays,"g09_11_models")
