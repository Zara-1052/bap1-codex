# From research/R   Rscript verification/rna/check_65p14b_16.R
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/autosome_resampling.R")
a <- read_npz(file.path(capture5,"panels.npz"),c("k27me3","k119ub","k27me3_bins"))
b <- read_npz(file.path(capture5,"verification.npz"))
ordered <- read_panel_file("historical_splines.rds")
tr <- read_panel_file("control_measures.rds")
ranks <- read_panel_file("signal_groups.rds")
arrays <- checks <- list()
for (name in names(ordered)) {
  fit <- ordered[[name]]
  for (field in c("coef","fitted","CI")) {
    key <- paste(name,field,sep="_")
    observed <- if(field=="fitted") fit$probability else fit[[field]]
    arrays[[key]] <- part4(key,observed,b[[key]],tol=if (field=="CI") 1e-12 else 0)
  }
}
for (mark in c("k27me3","k119ub")) {
  arrays[[mark]] <- part4(mark,tr[[mark]]$mean,a[[mark]],tol=1e-12)
}
arrays$decile <- part4("K27 ranks",ranks[[1]]$input-1L,a$k27me3_bins)
arrays$peak <- part4("K27 direct",tr$k27me3$mean,b$v0,1e-12)
arrays$wider <- part4("K27 +/-2kb",tr$k27me3$mean_2kb,b$v2,1e-12)
arrays$wider_bins <- part4("K27 extended membership",ranks[[2]]$input,quantile_group(b$v2,10L,TRUE)$id)
arrays5(arrays,"14b_16_inputs")
deciles <- read5("control_deciles")
top <- read5("control_top")[1,]
top$comparison <- "Down vs below threshold; top ctrl H3K27me3 decile vs rest"
all <- subset(read5("signal_order"),version=="input")
checks$decile <- check5("p3b_gst_down_by_ctrl_k27me3_decile",deciles,"ctrl_H3K27me3_decile")
checks$top <- check5("p3b_top_decile_odds",top)
checks$p <- compare_sheet(top["p"],ref5("p3b_top_decile_odds")["p"],"Fisher top",atol=0,rtol=1e-8,
                          signed="p",hits="p")
checks$both <- check5("k27me3_decile_down_rate_reimplemented",all,c("window","decile"),second5,4L)
finish5(checks,"16")
