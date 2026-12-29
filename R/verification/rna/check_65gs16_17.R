# From research/R   Rscript verification/rna/check_65gs16_17.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
tests <- arrays <- list()
current <- read_scale("sec75_scales.tsv")
historical <- current[!grepl("outside|percentile_full",current$analysis),]
tests$original <- check_gst(old_scale,"sec75_scales.tsv",historical,c("analysis","cls"),tol=1e-10,signs="median")
tests$independent <- check_gst(old_scale,"v_sec75.tsv",read_scale("sec75_reconstruction.tsv"),"gene_class",TRUE,tol=1e-10)
labels <- read.delim(file.path(lab_tables,"75_mecp2_peak_gene_summary.tsv"),quote="",check.names=FALSE)
peaks <- read_scale("peak_classes.tsv.gz")
tests$symbols <- compare_sheet(peaks[names(labels)],labels,"all laboratory symbol assignments","SYMBOL",
      atol=1e-12,rtol=1e-12,hits="min_fdr",signed="mean_fold")
genes <- read_scale("section75_rejoined.tsv.gz")
arrays$weighted <- part4("all 9822 released effects",genes$recovered,genes$mecp2_mean_fold,1e-12,sign_test=TRUE)
arrays$zero <- part4("retained arithmetic means",genes$gene[genes$fallback],c("Sf3b4","Kng1"))
arrays$classes <- part4("full laboratory classes",
      c(sum(peaks$n_up>0),sum(peaks$n_up==0 & peaks$n_down>0),sum(peaks$n_up+peaks$n_down==0)),
      c(2052,518,18625))
d <- read_scale("sec75_tipping.tsv")
tests$shift <- check_gst(old_scale,"sec75_tipping.tsv",d[!grepl("outside|percentile_full",d$run),],"run",tol=1e-10)
other <- read_scale("lab_shift_grid.tsv")
tests$alternate <- check_gst(old_scale,"v_tipping.tsv",other,"delta",TRUE)
se <- read_scale("reconstructed_errors.rds")
arrays$assigned <- part4("recovered SE count",sum(!se$valid),60L)
j <- which.min(abs(other$UP-other$DOWN))
arrays$equal <- part4("closest original-only balance",as.numeric(other[j,]),c(-.24,5754,5567))
finish_gst(tests,"s16_17")
finish_arrays(arrays,"s16_17_details")
