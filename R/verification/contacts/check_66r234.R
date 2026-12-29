# Rscript verification/contacts/check_66r234.R
# Nominal tests and 15-digit exports allow 1e-11 absolute and 1e-10
# relative. Compare tail probabilities on the log scale when nonzero,
# including probabilities below 1e-308. Counts and group decisions exact.
source("verification/contacts/compare.R")
folder <- "66_noncg/tables/legacy58"
lab <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
          "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
read <- function(folder,file) as.data.table(read.delim(file.path(folder,paste0(file,".tsv")),check.names = FALSE))
check <- function(name,reference,key,x = read(folder,name)) {
    y <- read(lab,reference)
    merged <- merge(x,y,by = key,sort = FALSE)
    probabilities <- grep("(_p$|^p_value$|^wilcox_p_)",names(y),value = TRUE)
    for (field in probabilities) {
        a <- merged[[paste0(field,".x")]]
        b <- merged[[paste0(field,".y")]]
        stopifnot(identical(a == 0,b == 0),identical(a < .05,b < .05))
        keep <- which(a > 0 & b > 0)
        stopifnot(max(c(0,abs(log(a[keep]) - log(b[keep])))) < 1e-9)
    }
    check_columns(x,y,name,key,tolerance = 1e-11,relative = 1e-10,exact = c("n","quartile"))
}
quartiles <- read(folder,"quartiles")
trends <- read(folder,"trends")
compare <- list(
    check("peak_groups","57_ecker_noncg_validation_summary","group"),
    check("pooled","57_ecker_correlation","metric"),
    check("regression","58_noncg_regression_comparison","model"),
    check("gains","58_noncg_dose_response_up",c("residual_type","quartile"),quartiles[startsWith(group,"MeCP2-Up")]),
    check("losses","58_noncg_dose_response_down",c("residual_type","quartile"),quartiles[group == "MeCP2-Down (OLS)"]),
    check("joint","58_noncg_joint_stratification",c("cg_group","ch_group")),
    check("trends","58_noncg_trend_tests",c("group","test"),trends))
jt <- trends[startsWith(test,"Jonckheere")]
reference <- read(lab,"58_noncg_trend_tests")[startsWith(test,"Jonckheere")]
compare$ordered <- check_columns(jt,reference,"all ordered pairs",c("group","test"),fields = "statistic")
# Independent membership from the saved Ecker table, including the order
# governing a seeded residual draw. Do not use those values for estimation.
all_rows <- read(lab,"57_ecker_peak_signal")
historical <- read(lab,"56_mecp2_peak_annotated")
all_rows <- merge(as.data.frame(all_rows),as.data.frame(historical[,.(chr = Chr,start = Start,end = End,cg_mc_log2fc)]),
                by = c("chr","start","end"),all.x = TRUE)
data <- readRDS(file.path(folder,"strata.rds"))
for (name in names(data$sets)) {
    test <- data$sets[[name]]
    kind <- if (startsWith(name,"MeCP2-Up")) "MeCP2 Up" else "MeCP2 Down"
    z <- subset(all_rows,mecp2_class == kind & is.finite(ecker_ch) & is.finite(residual))
    breaks <- quantile(z$ecker_ch,0:4/4)
    z$quartile <- 1L + rowSums(outer(z$ecker_ch,breaks[2:4],">"))
    compare[[name]] <- check_columns(test,z,name,fields = c("chr","start","end","quartile"))
}
write_comparisons(compare,"66r234.tsv")
