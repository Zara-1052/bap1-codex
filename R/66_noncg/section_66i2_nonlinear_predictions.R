# 66_noncg/section_66i2_nonlinear_predictions.R
# Do the CA and CAC associations survive nonlinear comparisons?
# Unit  a test observation on one of five held-out chromosome folds
# Inputs  66g2 features and the eligibility and density definitions from 66i1
# Outputs  66_noncg/tables/trees_{model,gain}_*.tsv and predictions/trees_*.parquet
# Working directory  research/R. Rscript 66_noncg/section_66i2_nonlinear_predictions.R
# Set OMP_NUM_THREADS=1 before Rscript to match the original estimator.

suppressPackageStartupMessages(library(data.table))
source("66_noncg/prediction_inputs.R")
source("66_noncg/chromosome_prediction.R")
source("shared/precision.R")
setDTthreads(1L)
Sys.setenv(JOBLIB_MULTIPROCESSING = "0")
out <- "66_noncg/tables"
folder <- "66_noncg/predictions"
dir.create(folder, showWarnings = FALSE)
methods <- strsplit(Sys.getenv("NONCG_METHODS","emseq,wgbs"),",",fixed=TRUE)[[1]]
# The archived runs use the 10 kb grid. The original program also
# supported comparison on either GST peak set, without an archived fit.
mark <- Sys.getenv("NONCG_TREE_FEATURE","tile")
stopifnot(mark %in% c("tile","GST401","GSTbroad"), all(methods %in% pilot_methods))
frame <- predictor_panel(mark)
estimator <- reticulate::import("sklearn.ensemble", convert = FALSE)$HistGradientBoostingRegressor
cat("scikit-learn", reticulate::py_to_r(reticulate::import("sklearn", convert = FALSE)$`__version__`), "\n")

# 66i2.1  The reference contains the same chromatin and DNA features,
# plus measurement coverage. Keep missing values visible to the trees.
tree_features <- function(method) {
    terms <- prediction_models(method,"primary")$extended
    field <- function(label, types) paste(method, label, types, sep = "_")
    if (mark == "tile") {
        terms <- c(terms, cg_terms, "pc1_ctrl", "pc1_diff")
        for (context in c("CA","CAC","CC","CTC")) {
            terms <- c(terms, field(context,c("min","mean_n","assayed")))
        }
    } else terms <- c(terms,"pc1_ctrl","pc1_diff")
    common <- unique(terms)
    change <- field("CA",c("diff","diff_perkb"))
    level <- field("CA",c("mid","mid_perkb"))
    negative <- field("CA",c("control","control2"))
    cc <- field("CC",c("diff","diff_perkb","mid","mid_perkb"))
    cac <- field("CAC",c("diff","diff_perkb","mid","mid_perkb"))
    without_ub <- setdiff(common, c("adult_ub_log","adult_ub_mid"))
    without_cg <- setdiff(common, c(cg_density,cg_terms))
    spec <- list(reference = common, plus_mean_CA = c(common,level), plus_CA = c(common,level,change),
        plus_null = c(common,level,negative), plus_CC = c(common,cc), plus_CAC = c(common,cac),
        plus_CA_CAC = c(common,level,change,cac), plus_CA_noUb = c(without_ub,level,change),
        plus_CA_noCG = c(without_cg,level,change))
    if (mark != "tile") spec <- spec[1:5]
    stopifnot(all(vapply(spec,function(fields) !anyDuplicated(fields),TRUE)))
    spec
}
pairs <- data.table(
    smaller = c("reference","reference","plus_mean_CA","plus_mean_CA","reference","reference","plus_CA","plus_CA_noUb","plus_CA_noCG"),
    larger = c("plus_mean_CA","plus_CA","plus_CA","plus_null","plus_CC","plus_CAC","plus_CA_CAC","plus_CA","plus_CA"))

# 66i2.2  Fit one model using all chromosomes outside each test fold -------
# Early stopping is disabled. The fixed number of trees and the number
# of leaves are shared by every feature comparison.
predict_trees <- function(data, fields) {
    x <- as.matrix(data[, ..fields])
    storage.mode(x) <- "double"
    stopifnot(!any(is.infinite(x)))
    prediction <- rep(NA_real_, nrow(data))
    for (k in 0:4) {
        test <- data$fold5 == k
        stopifnot(!length(intersect(data$chrom[test],data$chrom[!test])))
        model <- estimator(max_iter = 140L, max_leaf_nodes = 15L, min_samples_leaf = 100L,
                     l2_regularization = 1, learning_rate = .08, early_stopping = FALSE, random_state = 2026L)
        model$fit(x[!test, , drop = FALSE], data$target[!test])
        prediction[test] <- array_from_file(model$predict(x[test, , drop = FALSE]))
    }
    stopifnot(all(is.finite(prediction)))
    prediction
}

# 66i2.3  Score restricted populations using the same fitted predictions ---
# This restriction of the test population is distinct from a new fit
# after excluding all training examples with a GST overlap.
for (method in methods) {
    use <- prediction_eligible(frame,mark,method)
    if (mark == "tile") {
        use <- use & is.finite(frame[[paste0(method,"_CAC_diff")]]) & is.finite(frame[[paste0(method,"_CTC_diff")]])
    }
    data <- frame[use]
    designs <- tree_features(method)
    compare <- pairs[smaller %in% names(designs) & larger %in% names(designs)]
    predictions <- list()
    for (name in names(designs)) {
        fields <- designs[[name]]
        cat(method, mark, name, nrow(data), "observations,", length(fields), "predictors\n")
        predictions[[name]] <- predict_trees(data, fields)
        cat("R2", 1 - sum((data$target - predictions[[name]])^2) / sum((data$target - mean(data$target))^2), "\n")
        invisible(gc(FALSE))
    }
    populations <- if (mark == "tile") c("all","no_diff_GST","no_GST") else "all"
    test <- list()
    for (name in populations) {
        select <- comparison_population(data,name)
        metadata <- data.table(feature = mark, method, outcome = "target", kind = "trees", population = name, within_bp = 0L)
        test[[name]] <- prediction_stats(data$target[select], lapply(predictions, function(y) y[select]),
                      data$chrom[select], compare, metadata, ranks = TRUE)
    }
    stem <- paste(method,mark,sep = "_")
    write_precise(rbindlist(lapply(test,"[[","summary")),file.path(out,paste0("trees_model_",stem,".tsv")))
    write_precise(rbindlist(lapply(test,"[[","gain")),file.path(out,paste0("trees_gain_",stem,".tsv")))
    diagnosis <- cbind(data[, .(row,chr,start,end,fold5,target)], as.data.table(predictions))
    store_features(diagnosis,file.path(folder,paste0("trees_",stem,".parquet")))
    saveRDS(list(model_columns = designs, selected = which(use), scores = test),
            file.path(folder,paste0("trees_",stem,"_details.rds")))
    cat("Saved tree scores and assignments for", stem, "\n")
}
