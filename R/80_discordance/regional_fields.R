# 80_discordance/regional_fields.R
# Shared 25 kb measurements inherited from the earlier context study.
# The term names are retained to identify each model's actual inputs.
source("80_discordance/intervals.R")
region_directory <- function() Sys.getenv("BAP1_REGIONAL",discord_tables)
regional_data <- function() readRDS(file.path(region_directory(),"regional.rds"))
regional_base <- c("log_nref","fraction_covered","log_genes_bp","log_islands_bp","log_ntss",
    "log_atac_bp","log_ac_bp","log_ub_bp","gc_frac","cac_number","cac_coverage","cc_number")
regional_rna <- c("cov_mean","cov_change","cov_log","cov_logfold","near_100_mean","near_100_change",
    "near_500_mean","near_500_change","te_exp","te_delta","te_n","wb_exp","wb_delta","p12_exp",
    "p12_delta","dev_exp","dev_delta","cov_count","clear_all_0","clear_all_100")
context_variables <- function() {
  pc <- c("P13_meanpc","P13_change","adult_meanpc","adult_change","P13_ctrl","adult_ctrl")
  restricted <- c("kept_bp","ub_outside","full_n","full_fraction","full_total","far_CAC_diff","far_CC_diff",
                  "distal_n","distal_total")
  support <- c("both","flip","nref","ncg","genes_bp","ntss","islands_bp","ac_bp","atac_bp","ub_bp")
  contexts <- c(paste0("all_",c("CAC","CC","CTC","other_CA"),"_diff"),
      "all_CAC_base","all_CAC_n","emseq_CAC","wgbs_CAC","emseq_CC","wgbs_CC","wgc_delta_pool",
      "adult_gst_response","adult_gst_baseline")
  names <- c(paste0("P12_",c("ub","ac","me3")),
             paste0("adult_",c("ub","ac","me3","atac","k36me2","k36me3","ring","z")))
  chromatin <- unlist(lapply(names,function(key)
                    paste(key,c("response","meanrank","logdiff","baseline"),sep="_")))
  dna <- unlist(lapply(c("P12","adult"),function(age)
              paste(age,c("total","fraction","mc","hmc"),"response",sep="_")))
  c("chrom","start","end",regional_base,pc,regional_rna,restricted,support,contexts,chromatin,dna)
}
# One library receives one vote within a collection, and each
# collection gets an equal vote regardless of its library count.
mean_columns <- function(x,fields) {
  stopifnot(length(fields)>0L,all(fields %in% names(x)))
  Reduce(`+`,x[fields])/length(fields)
}
