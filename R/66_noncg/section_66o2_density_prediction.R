# 66_noncg/section_66o2_density_prediction.R
# Can a nonlinear DNA-density model reproduce the observed GST distribution?
# Unit  one ATAC locus, with all zones and genotypes in the same chromosome fold
# Inputs  the 66o1 ATAC profile for the two zones and conditions
# Outputs  tables/calibration_{all,other}.tsv and predictions/calibration_*.rds
# Working directory  research/R. Rscript 66_noncg/section_66o2_density_prediction.R
# Use one OMP thread and the original scikit-learn environment.

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("66_noncg/element_calibration.R")
setDTthreads(1L)
Sys.setenv(JOBLIB_MULTIPROCESSING = "0")
folder <- "66_noncg/tables"
out <- "66_noncg/predictions"
modes <- strsplit(Sys.getenv("NONCG_TRAINING","all,other"),",",fixed = TRUE)[[1]]
stopifnot(all(modes %in% c("all","other")))
d <- readRDS(file.path(folder,"calibration_loci.rds"))
estimator <- reticulate::import("sklearn.ensemble",convert = FALSE)$HistGradientBoostingRegressor
cat("scikit-learn",reticulate::py_to_r(reticulate::import("sklearn",convert = FALSE)$`__version__`),"\n")

# 66o2.1  Neither the genotype label nor GST itself is a predictor
# A monotone fit constrains both modified-site densities to have
# nondecreasing effects. Other fits can use zone or chromatin context.
chemistry <- c(calibration_DNA,"zone")
designs <- list(monotone = calibration_main,two_densities = calibration_main,
          with_zone = c(calibration_main,"zone"),chemistry = chemistry,chem_ATAC = c(chemistry,"atac"),
          chem_hist = c(chemistry,calibration_histone),chem_all = c(chemistry,"atac",calibration_histone))
fold <- (as.integer(sub("chr","",d$chrom))-1L) %% 5L
observed <- as_feature_matrix(d,"gst")[,1]
evaluation <- list(all = rep(TRUE,nrow(d)),enhancer = d$wt_active_enh,
                   distal = d$tss_dist > 2000L & !d$cgi,isolated = d$isolated)
print(by_element(observed)[1:3,])
print(table(fold,d$direction))

# 66o2.2  Train either on all loci or only the nonsignificant ATAC set
# Both genotypes and both zones remain together. The estimator can route
# missing rates to a separate branch. Negative forecasts are clipped at zero.
fit_model <- function(x,training,increasing) {
    constraint <- if (increasing) list(1L,1L) else NULL
    prediction <- rep(NA_real_,length(observed))
    for (k in 0:4) {
        train <- which(rep(fold != k & training,each = 4L))
        test <- which(rep(fold == k,each = 4L))
        learner <- estimator(max_iter = 100L,learning_rate = .08,min_samples_leaf = 160L,
                    max_leaf_nodes = 13L,l2_regularization = 1.0,early_stopping = FALSE,
                    monotonic_cst = constraint,random_state = 941L)
        learner$fit(x[train,,drop = FALSE],observed[train])
        prediction[test] <- array_from_file(learner$predict(x[test,,drop = FALSE]))
    }
    stopifnot(all(is.finite(prediction)))
    list(clipped = sum(prediction < 0),value = by_element(pmax(prediction,0)))
}

# 66o2.3  Compare ratios formed after versus before averaging loci
# The locus calculation uses a 0.25 offset. The aggregate ratio needs
# no offset and is the response used in the density-only comparison.
evaluate <- function(yhat,rows) {
    a <- by_element(observed)[rows,,drop = FALSE]
    b <- yhat[rows,,drop = FALSE]
    measured <- colMeans(a)
    forecast <- colMeans(b)
    effect <- density_contrast(measured)
    predicted <- density_contrast(forecast)
    truth <- density_contrast(a+.25)
    value <- density_contrast(b+.25)
    data.table(n = length(rows),observed = effect,predicted,residual = effect - predicted,
            observed_core = log2(measured[2]/measured[1]),predicted_core = log2(forecast[2]/forecast[1]),
            observed_flank = log2(measured[4]/measured[3]),predicted_flank = log2(forecast[4]/forecast[3]),
            observed_locus = mean(truth),predicted_locus = mean(value),locus_rmse = sqrt(mean((truth-value)^2)),
            locus_r2 = 1-sum((truth-value)^2)/sum((truth-mean(truth))^2),
            residual_center_mean = mean(a[,1:2]-b[,1:2]),residual_flank_mean = mean(a[,3:4]-b[,3:4]))
}
for (mode in modes) {
    train <- if (mode == "other") d$direction == "other" else rep(TRUE,nrow(d))
    results <- predictions <- list()
    for (model in names(designs)) {
        x <- as_feature_matrix(d,designs[[model]])
        fit <- fit_model(x,train,model == "monotone")
        predictions[[model]] <- fit$value
        for (group in c("loss","gain","other")) for (subset in names(evaluation)) {
            index <- which(d$direction == group & evaluation[[subset]])
            tag <- data.table(training = mode,model,group,subset,clipped_overall = fit$clipped)
            results[[paste(model,group,subset)]] <- cbind(tag,evaluate(fit$value,index))
        }
        print(results[[paste(model,"loss","all")]][,.(training,model,n,observed,predicted,residual,locus_r2)])
        invisible(gc(FALSE))
    }
    saveRDS(list(row = d$row,fold = fold,eligible = train,designs = designs,forecasts = predictions),
                 file.path(out,paste0("calibration_",mode,".rds")))
    write_precise(rbindlist(results),file.path(folder,paste0("calibration_",mode,".tsv")))
    cat("Saved",mode,"training summaries in",folder,"\n")
}
