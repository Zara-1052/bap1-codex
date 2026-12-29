# 66_noncg/section_66o4_calibration_limits.R
# Can one common increasing response to mean DNA density reproduce the GST contrast?
# Unit  the condition-specific mean center and flank of an ATAC population
# Inputs  66o1 measurements and 66o2 predictions on held-out chromosomes
# Outputs  tables/calibration_{relative,means,hill_summary}.tsv and calibration_hill.tsv.gz
# Working directory  research/R. Rscript 66_noncg/section_66o4_calibration_limits.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("66_noncg/element_calibration.R")
setDTthreads(1L)
out <- "66_noncg/tables"
d <- readRDS(file.path(out,"calibration_loci.rds"))
loss <- d$direction == "loss"
other <- d$direction == "other"
gst <- by_element(as_feature_matrix(d,"gst")[,1])
np <- reticulate::import("numpy",convert = FALSE)
# 66o4.1  Subtract the other-site prediction from the loss-site estimate
# Estimate both changes within each group before subtracting. This
# adjustment is deliberately on the log scale.
loss_mean <- colMeans(gst[loss,])
observed <- density_contrast(loss_mean)
reference <- density_contrast(colMeans(gst[other,]))
error <- list()
for (mode in c("other","all")) {
    predictions <- readRDS(file.path("66_noncg/predictions",paste0("calibration_",mode,".rds")))
    stopifnot(identical(predictions$row,d$row))
    for (name in names(predictions$forecasts)) {
        model <- predictions$forecasts[[name]]
        delta <- density_contrast(colMeans(model[loss,]))
        control <- density_contrast(colMeans(model[other,]))
        error[[paste(mode,name)]] <- data.table(training = mode,model = name,observed,predicted = delta,
              observed_other = reference,predicted_other = control,observed_diff = observed-reference,
              predicted_diff = delta-control,relative_error = (delta-control)-(observed-reference))
    }
}
relative <- rbindlist(error)
print(relative[training == "other",.(model,observed_diff,predicted_diff,relative_error)])
write_precise(relative,file.path(out,"calibration_relative.tsv"))

# 66o4.2  Compute density averages with the same locus denominator
# A common zone-specific multiplier cancels in the genotype effect.
# Still report how large a multiplier would match the control ratio.
density <- sapply(calibration_main,function(name) {
    y <- by_element(as_feature_matrix(d,name)[,1])
    colMeans(y[loss,])
})
baseline <- loss_mean[1]/loss_mean[3]
means <- data.table(arm = ordering,gst = unname(loss_mean),as.data.table(density))
print(means)
write_precise(means,file.path(out,"calibration_means.tsv"))

# 66o4.3  This is a parameter scan on group means. It cannot identify
# an affinity or exclude a nonlinear response at individual sites.
weights <- c(0,.25,.5,1,2,4,10,Inf)
exponents <- c(1,1.5,2,3,4,6,8)
background <- c(0,.01,.05,.1,.2,.5,1)
rows <- list()
for (alpha in weights) {
    signal <- if (is.finite(alpha)) density[,"dmCG"] + alpha*density[,"dCAC"] else density[,"dCAC"]
    limits <- c(.1*min(signal),10*max(signal))
    mid <- array_from_file(np$geomspace(limits[1],limits[2],161L))
    for (power in exponents) for (bg in background) {
        level <- bg + 1/(1 + outer(mid,signal,"/")^power)
        predicted <- density_contrast(level)
        rows[[paste(alpha,power,bg)]] <- data.table(CAC_weight = alpha,exponent = power,background = bg,
            threshold = mid,prediction = predicted,predicted_control_ratio = level[,1]/level[,3],
            required_center_multiplier = baseline*level[,3]/level[,1],error = abs(predicted-observed))
    }
}
scan <- rbindlist(rows)
summary <- scan[,.(n = .N,min_prediction = min(prediction),best_error = min(error),
         n_near = sum(error < .05),minimum_multiplier = if (any(error < .05))
              min(required_center_multiplier[error < .05]) else NA_real_),by = exponent]
print(summary)
write_precise(scan,file.path(out,"calibration_hill.tsv.gz"))
write_precise(summary,file.path(out,"calibration_hill_summary.tsv"))
cat("Saved",nrow(scan),"mean-density cases and both forecast comparisons in",out,"\n")
