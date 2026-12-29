# From research/R   Rscript verification/rna/check_65gs08_12.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
checks <- arrays <- list()
summary <- read_scale("deseq_summary.tsv")
old <- list.files(file.path(old_scale,"results/deseq"),pattern="^deseq_summary__.*tsv$")
stopifnot(length(old)==12)
for (file in old) {
  id <- sub("^deseq_summary__","",sub("[.]tsv$","",file))
  model <- summary[summary$id==id,]
  checks[[id]] <- check_gst(old_scale,paste0("deseq/",file),model,tol=1e-8)
}
checks$calls <- check_gst(old_scale,"repro_calls.tsv",read_scale("repro_calls.tsv"),"lab")
agreements <- read_scale("model_agreement.tsv")
arrays$agreement <- part4("published fold and p correlations",c(agreements$pearson,agreements$spearman),
                           c(.9949284795273265,.9938791414013711),1e-10)
checks$lib <- check_gst(old_scale,"class_shares_libraries.tsv",read_scale("class_shares_libraries.tsv"),"track")
checks$effect <- check_gst(old_scale,"class_shares_effects.tsv",read_scale("class_shares_effects.tsv"),
                           c("stage","batch","cls"),signs=c("log2_share_effect","log2_effect_lab_scale"))
union <- read_scale("unique_peak_counts.tsv")
totals <- subset(read_gst("interval_totals.tsv"),rule=="q30u")
arrays$union <- part4("original 65ga08 union sizes",union$all,totals$any_hit[match(union$track,totals$track)])
finish_gst(checks,"s08_12")
finish_arrays(arrays,"s08_12_details")
