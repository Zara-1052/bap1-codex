# From research/R   Rscript verification/rna/check_65gs13.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
checks <- list()
old <- function(path) subset(read_scale(path),assignment=="original")
checks$sample <- check_gst(old_scale,"heldout_libraries.tsv",old("heldout_libraries.tsv"),"track")
checks$effect <- check_gst(old_scale,"heldout_contrasts.tsv",old("heldout_contrasts.tsv"),c("stage","batch"))
checks$spread <- check_gst(old_scale,"scale_spread.tsv",subset(read_scale("scale_spread.tsv"),scale!="sf_outside"),
           c("scale","stage","batch","genotype"))
checks$frip <- check_gst(old_scale,"frip_age.tsv",old("frip_age.tsv"),c("age","genotype"))
checks$closure <- check_gst(old_scale,"sec75_closure.tsv",old("sec75_closure.tsv"),c("stage","batch"))
checks$median <- check_gst(old_scale,"ns_aggregate_vs_median.tsv",read_scale("ns_aggregate_vs_median.tsv"),"batch")
finish_gst(checks,"s13")
