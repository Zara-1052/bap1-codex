# 32_promoters/promoter_models.R
# Define the information available for each promoter fit. Neither RNA
# outcome enters a predictor list. The prefix order follows the feature table.
source("32_promoters/promoter_features.R")
source("32_promoters/prediction_error.R")
Sys.setenv(JOBLIB_MULTIPROCESSING = "0")
predictor_groups <- list(promoter = "local", linear = c("local","linear"),
    preference = c("local","linear","pref"), remodeling = c("local","linear","dyn"),
    both = c("local","linear","pref","dyn"), body = c("local","linear","body"),
    body_contacts = c("local","linear","body","pref","dyn"),
    compartment = c("local","linear","body","domain"),
    compartment_contacts = c("local","linear","body","domain","pref","dyn"),
    background = c("local","linear","body","domain","background"),
    background_pref = c("local","linear","body","domain","background","pref"),
    background_dyn = c("local","linear","body","domain","background","dyn"),
    all = c("local","linear","body","domain","background","pref","dyn"))
model_pairs <- data.table(
    model1 = c("promoter","linear","linear","linear","preference","remodeling","linear","body","body",
               "compartment","compartment","background","background","background","background_pref","background_dyn"),
    model2 = c("linear","preference","remodeling","both","both","both","body","body_contacts","compartment",
               "compartment_contacts","background","background_pref","background_dyn","all","all","all"))
predictor_names <- function(d, groups) {
    fields <- names(d)[sub("_.*", "", names(d)) %in% groups]
    stopifnot(length(fields) > 0L, !any(grepl("_lfc", fields)))
    fields
}

# The original pilot never uses the five reserved chromosomes, even for
# training. The reserved comparison fits once and tests all five together.
chromosome_folds <- function(chromosome, phase) {
    if (phase == "pilot") stopifnot(!any(chromosome %in% holdout))
    if (phase == "reserved") {
        selected <- chromosome %in% holdout
        return(list(list(train = which(!selected), test = which(selected))))
    }
    stopifnot(phase %in% c("pilot","full"))
    lapply(sort(unique(chromosome), method = "radix"), function(ch) {
        list(train = which(chromosome != ch), test = which(chromosome == ch))
    })
}

# Training means and population SDs only. Clipping changes the mean, so
# center again when including the unpenalized intercept in ridge regression.
# Return the query predictions and the slopes in predictor order.
fit_promoter <- function(x, y, train, test, method) {
    a <- x[train, , drop = FALSE]
    b <- x[test, , drop = FALSE]
    if (method == "ridge") {
        center <- colMeans(a)
        a <- sweep(a, 2L, center)
        scale <- sqrt(colMeans(a^2))
        scale[scale == 0] <- 1
        a <- sweep(a, 2L, scale, "/")
        b <- sweep(sweep(b, 2L, center), 2L, scale, "/")
        a[] <- pmin(6, pmax(-6, a))
        b[] <- pmin(6, pmax(-6, b))
        after <- colMeans(a)
        centered <- sweep(a, 2L, after)
        y_mean <- mean(y[train])
        gram <- crossprod(centered)
        diag(gram) <- diag(gram) + .02 * length(train)
        factor <- chol(gram)
        rhs <- crossprod(centered, y[train] - y_mean)
        beta <- as.vector(backsolve(factor, forwardsolve(t(factor), rhs)))
        estimate <- as.vector(sweep(b, 2L, after) %*% beta) + y_mean
        return(list(prediction = estimate, coefficients = beta))
    }
    # Keep the original histogram tree estimator and its binning behavior.
    # R constructs each training set and all inspected features explicitly.
    stopifnot(method == "tree")
    estimator <- reticulate::import("sklearn.ensemble", convert = FALSE)$HistGradientBoostingRegressor(
           max_iter = 100L, learning_rate = .06, l2_regularization = 1,
           max_leaf_nodes = 12L, min_samples_leaf = 65L, early_stopping = FALSE, random_state = 8955L)
    estimator$fit(a, y[train])
    list(prediction = array_from_file(estimator$predict(b)), coefficients = NULL)
}

predict_promoters <- function(d, phase, method = "ridge", groups = predictor_groups, endpoint = "adult_lfc") {
    stopifnot(!anyDuplicated(d$name), all(is.finite(d[[endpoint]])))
    folds <- chromosome_folds(d$chrom, phase)
    y <- d[[endpoint]]
    out <- d[, .(name, Ensembl_ID, chrom, tss)]
    out[, y := d[[endpoint]]]
    slopes <- list()
    for (label in names(groups)) {
        fields <- predictor_names(d, groups[[label]])
        x <- as.matrix(d[, ..fields])
        storage.mode(x) <- "double"
        stopifnot(all(is.finite(x)))
        prediction <- rep(NA_real_, nrow(d))
        for (fold in folds) {
            test <- fold$test
            stopifnot(!any(d$chrom[test] %in% d$chrom[fold$train]))
            fit <- fit_promoter(x, y, fold$train, test, method)
            prediction[test] <- fit$prediction
            if (!is.null(fit$coefficients)) {
                held <- paste(sort(unique(d$chrom[test]), method = "radix"), collapse = ",")
                slopes[[length(slopes) + 1L]] <- data.table(model = label, held_out = held,
                                                           predictor = fields, beta = fit$coefficients)
            }
        }
        out[, (label) := prediction]
    }
    if (phase == "reserved") out <- out[chrom %in% holdout]
    stopifnot(!anyNA(out))
    list(predictions = out, coefficients = rbindlist(slopes))
}
model_accuracy <- function(est, labels) {
    rbindlist(lapply(labels, function(label) {
        y <- est$y
        x <- est[[label]]
        data.table(model = label, n_genes = length(y), n_chrom = uniqueN(est$chrom),
                   q2 = prediction_q2(y, x), rho = cor(y, x, method = "spearman"),
                   r = cor(y, x), mae = mean(abs(y - x)), rmse = sqrt(mean((y - x)^2)))
    }))
}

# Each association reuses the very same held-out genes as the prediction.
residual_associations <- function(d, est) {
    i <- match(est$name, d$name)
    fields <- predictor_names(d, c("pref","dyn","linear","background","domain","body","local"))
    y <- est$y
    rbindlist(lapply(fields, function(name) {
        x <- d[[name]][i]
        if (min(x) == max(x)) return(NULL)
        values <- vapply(c("promoter","linear","body","background"), function(model) {
            cor(x, y - est[[model]], method = "spearman")
        }, 0)
        data.table(predictor = name, rna = cor(x, y, method = "spearman"),
                   after_promoter = values[1], after_linear = values[2],
                   after_body = values[3], after_background = values[4])
    }))
}
