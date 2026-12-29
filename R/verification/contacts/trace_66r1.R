# Rscript verification/contacts/trace_66r1.R
# Resolve the source of the one value outside 1e-12 in the 57 comparison.
# Retain the failed comparison and test the original 56-to-57 transfer
# independently from a full fresh calculation. Run again on EC2 with
# LD_PRELOAD=/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.7.1 to show
# the sensitivity of the QR residual to the system reference BLAS.
source("verification/contacts/compare.R")
out <- "verification/contacts"
branch <- if (grepl("blas/libblas",Sys.getenv("LD_PRELOAD"))) "reference" else "mariner"
folder <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables"
prior <- fread(file.path(folder,"56_mecp2_peak_annotated.tsv"))
later <- fread(file.path(folder,"57_ecker_peak_signal.tsv"))
x <- readRDS("66_noncg/tables/legacy56/measured.rds")
now <- readRDS("66_noncg/tables/legacy58/peak_signal.rds")
stopifnot(identical(prior$Chr,later$chr),identical(prior$Start,later$start),identical(prior$End,later$end),
          identical(prior$residual,later$residual),identical(now$residual,x$residual))
rows <- which(is.finite(x$cg_mc_log2fc))
d <- x[rows]
q <- prior[rows]
fit <- lm(Fold ~ cg_mc_log2fc,data = d)
slope <- cov(d$cg_mc_log2fc,d$Fold) / var(d$cg_mc_log2fc)
closed <- mean(d$Fold) + slope * (d$cg_mc_log2fc - mean(d$cg_mc_log2fc))
diagnostic <- d[, .(Chr,Start,End,Fold,cg_mc_log2fc)]
diagnostic[, `:=`(archive_prediction = q$predicted_fold,archive_residual = q$residual,
         archive_gap = q$Fold - q$predicted_fold - q$residual,QR = as.numeric(residuals(fit)),
         fitted = as.numeric(fitted(fit)), predicted = as.numeric(predict(fit)),analytic = closed,
         QR_error = as.numeric(residuals(fit) - q$residual), analytic_error = Fold - closed - q$residual)]
print(diagnostic[order(-abs(QR_error))][1:5],digits = 17)
write_precise(diagnostic[abs(QR_error) > 1e-13 | abs(archive_gap) > 1e-13 | abs(analytic_error) > 1e-13],
              file.path(out,paste0("66r1_residual_",branch,".tsv")))
if (branch == "mariner") {
    stopifnot(identical(as.numeric(predict(fit)),d$predicted_fold), identical(as.numeric(residuals(fit)),d$residual))
    stopifnot(identical(which(abs(d$residual - q$residual) > 1e-12),which(abs(diagnostic$archive_gap) > 1e-12)),
              identical(rank(d$residual),rank(q$residual)),all(sign(d$residual) == sign(q$residual)))
    # Compare each new calculation in 57 to the same 1e-12 bound.
    # Treat the residual as a separate input and require exact transfer.
    write_comparisons(list(
        check_columns(now,later,"all 57 measurements",fields = setdiff(names(later),"residual"),
                     tolerance = 1e-12,exact = c("start","end")),
        check_columns(now,x,"new residual copied from 56",fields = "residual"),
        check_columns(later,prior,"original residual copied from 56",fields = "residual")
    ),"66r1_stage.tsv")
}
cat(branch,"max change from using predict() in 66q3",max(abs(diagnostic$predicted - diagnostic$fitted)),
    "and max QR residual error",max(abs(diagnostic$QR_error)),"\n")
