# From research/R   Rscript verification/rna/check_63e.R
source("verification/rna/check_table.R")
out <- "63_chromatin_identity/tables"
ref <- "../reviews/opus_audit/genotype_sweep_chromatin"
observed <- function(file) read.delim(file.path(out,paste0(file,".tsv")))
expected <- function(file) read.delim(file.path(ref,paste0(file,".tsv")))
checks <- list(compare_sheet(observed("calibration"),expected("calibration"),"unrounded",
                             atol=1e-12,rtol=5.01e-5),
  compare_sheet(observed("calibration_model"),expected("calibration"),"5g input",atol=0,rtol=0))
fields <- c("library","core","Ldist","prom","R","raw_core","raw_Ldist","raw_prom","raw_R","flank_A",
            "flank_B","count_source")
proxies <- observed("bigwig_calibrated")
archive <- subset(expected("genotype_chromatin_full"),startsWith(count_source,"bigwig_units/"))
checks$converted <- compare_sheet(proxies[fields],archive[fields],"converted",key="library")
printed <- data.frame(flank=c("flankB","flankA"),rho=c(.989,.991),median=c(-.050,-.065),
                      q25=c(-.135,-.147),q75=c(.039,.021))
actual <- observed("calibration_ratios")[names(printed)]
actual[-1] <- lapply(actual[-1],round,digits=3L)
checks$ratios <- compare_sheet(actual,printed,"calibrate.log",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/63e.tsv")
