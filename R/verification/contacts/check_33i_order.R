# Rscript verification/contacts/check_33i_order.R
# Check all three baseline ridge fits against the historical estimator.
# The R implementation determines each fold and its input matrix. The
# estimator in this verification file supplies independent score ordering.
source("verification/contacts/compare.R")
source("32_promoters/promoter_models.R")
source("33_compartments/pc_ridge.R")
inputs <- readRDS("33_compartments/tables/pc_predictors.rds")
reg <- reticulate::import("sklearn.linear_model", convert = FALSE)
prep <- reticulate::import("sklearn.preprocessing", convert = FALSE)
np <- reticulate::import("numpy", convert = FALSE)
data <- entries <- list()
for (population in c("switch","pooled","early")) {
    rows <- inputs$labels[[population]]
    d <- inputs$labels[rows]
    x <- as.matrix(inputs$features[rows, .(start_PC1, start_gene)])
    y <- d$adult_change
    native <- historical <- alternative <- numeric(length(y))
    for (fold in chromosome_folds(d$chrom, "full")) {
        train <- fold$train
        test <- fold$test
        native[test] <- fit_promoter(x, y, train, test, "ridge")$prediction
        alternative[test] <- pc_ridge(x, y, train, test)$prediction
        a <- np$ascontiguousarray(x[train, ])
        b <- np$ascontiguousarray(x[test, ])
        z <- prep$StandardScaler()$fit(a)
        fit <- reg$Ridge(alpha = .02 * length(train), solver = "cholesky")$fit(z$transform(a)$clip(-6, 6), y[train])
        historical[test] <- array_from_file(fit$predict(z$transform(b)$clip(-6, 6)))
    }
    data[[population]] <- d[, .(chrom, start, P13_ctrl, adult_change, higher, native = native,
                                historical = historical, alternative = alternative,
                                rank_native = rank(native), rank_historical = rank(historical),
                                rank_alternative = rank(alternative))]
    entries[[population]] <- data.table(population, n = nrow(d), native_changed = sum(native != historical),
                  target_changed = sum(alternative != historical), maximum = max(abs(native - historical)),
                  alternative_max = max(abs(alternative - historical)),
                  ranks_changed = sum(rank(native) != rank(historical)),
                  remaining = sum(rank(alternative) != rank(historical)))
}
summary <- rbindlist(entries)
print(summary)
ranks <- rbindlist(data, idcol = "population")
write_precise(summary, "verification/contacts/33i_order.tsv")
write_precise(ranks[rank_native != rank_historical | rank_alternative != rank_historical],
              "verification/contacts/33i_order_records.tsv")
stopifnot(all(summary$remaining == 0), all(summary$alternative_max < 1e-12))
