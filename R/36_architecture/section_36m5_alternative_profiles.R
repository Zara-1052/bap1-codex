# 36_architecture/section_36m5_alternative_profiles.R
# Can normal maturation and cell identity alone predict the mutant shift?
# Unit  a held-out chromosome and all incident edges or regional scores
# Inputs  36c1 reference and 36c2 lab profiles, 36m2 raw chromosome products
# Outputs  36_architecture/tables/{alternatives.tsv,alternative_coefs.tsv,
#          score_alternatives.tsv,alternative_folds.tsv.gz,alternative_designs.rds}
# Working directory  research/R. Rscript 36_architecture/section_36m5_alternative_profiles.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/partner_fit.R")
source("36_architecture/edge_algebra.R")
source("36_architecture/reference_changes.R")
source("36_architecture/contrast_statistics.R")
setDTthreads(1L)
out <- "36_architecture/tables"
data <- architecture_data(out)
d <- data$regions
lab <- data$libraries
chromosomes <- as.integer(sub("chr","", d$chrom))

# 36m5.1  Compare the observed change with a fixed family of profiles -----
# For P13, measure departures from P14. For adult and age contrasts use
# P56. Nonnegative weights here indicate an allowed direction of change.
# None of the coefficients is constrained to be a cell fraction.
reference_models <- function(basis, contrast) {
    first <- contrast == "P13"
    reference <- basis[, if (first) "B14" else "B56"]
    earlier <- if (first) c("B0","B7") else c("B0","B7","B14","B21","B28")
    later <- if (first) c("B21","B28","B56") else c("B175","old","B637")
    other <- if (first) c("Asty","MLIy","PC1y") else c("Astm","Oligm","MLIm","PC2m")
    younger <- basis[, earlier, drop = FALSE] - reference
    older <- basis[, later, drop = FALSE] - reference
    non <- basis[, other, drop = FALSE] - reference
    static <- cbind(static = basis[, "B14"] + basis[, "B56"])
    list(normal = cbind(normal = basis[, "B56"] - basis[, "B14"]),
         younger = younger, older = older, non_granule = non, younger_plus_non = cbind(younger, non),
         flexible_age = cbind(younger, older), flexible_mix = cbind(younger, older, non),
         static = static, static_plus_age = cbind(younger, older, static),
         static_plus_all = cbind(younger, older, non, static))
}
optimizer <- reticulate::import("scipy.optimize", convert = FALSE)
positive <- c("younger","older","non_granule","younger_plus_non")
fit_profile <- function(gram, x, y, positive) {
    A <- crossprod(x, gram %*% x)
    rhs <- drop(crossprod(x, gram %*% y))
    # R'R = A and R'z = rhs turn the constrained quadratic into
    # nonnegative least squares. Ask the original solver only for the
    # minimizing coefficients, then check active and free conditions.
    if (positive) {
        U <- chol(A)
        z <- forwardsolve(t(U), rhs)
        beta <- array_from_file(optimizer$nnls(U, z)[[0L]])
        gradient <- drop(A %*% beta) - rhs
        tolerance <- 1e-10 * max(1, abs(rhs))
        stopifnot(min(beta) >= 0, min(gradient) >= -tolerance,
                  all(abs(gradient[beta > 0]) <= tolerance))
    } else {
        beta <- drop(solve(A, rhs))
    }
    list(beta = beta, fitted = drop(x %*% beta))
}

# 36m5.2  Use the training mean as the baseline in each test fold ---------
# A trans edge appears in the two tests that withhold one of its two
# endpoints. Give each such contribution half weight. Cis edges and
# regional scores appear in a single held-out chromosome.
training_and_test <- function(products) {
    gram <- products$gram
    keys <- products$keys
    n <- dim(gram)[2L]
    folds <- lapply(0:18, function(ch) {
        fraction <- ((keys %/% 19L == ch) + (keys %% 19L == ch)) / 2
        train <- apply(gram[fraction == 0, , , drop = FALSE], c(2L,3L), sum)
        test <- apply(gram * fraction, c(2L,3L), sum)
        center <- train[-n,n] / train[n,n]
        transform <- rbind(diag(n - 1L), -center)
        list(train = center_products(train), test = crossprod(transform, test %*% transform),
             train_n = train[n,n], test_weight = test[n,n])
    })
    stopifnot(sum(vapply(folds, "[[", 0, "test_weight")) == sum(gram[,n,n]))
    folds
}

# 36m5.3  Run the original profile-only pass, then the individual edges ---
# The first score model forecasts the normal control age change. Apply
# the same candidate models and validation to both genotype effects.
sources <- paste0("raw_", external_maps)
matrix <- cbind(as.matrix(d[, ..sources]), data$lab$raw_color)
stopifnot(all(is.finite(matrix)))
profiles <- chromosome_products(matrix, c(external_maps, lab), chromosomes, chromosomes)
results <- coefficients <- fold_results <- designs <- list()
quadratic <- function(x, gram) sum(x * (gram %*% x))
for (measure in c("scores","near","ultra","trans")) {
    products <- if (measure == "scores") profiles else readRDS(file.path(out, paste0("gram_",measure,"_raw.rds")))
    basis <- profile_basis(products$labels)
    groups <- group_basis(basis, lab)
    whole <- center_products(apply(products$gram, c(2L,3L), sum))
    folds <- training_and_test(products)
    for (contrast in c("controlAge","P13","adult","interaction")) {
        observed <- drop(groups$means %*% four_groups[contrast, ])
        null <- vapply(folds, function(f) quadratic(observed, f$test), 0)
        models <- reference_models(basis, contrast)
        designs[[paste(measure, contrast)]] <- models
        for (model in names(models)) {
            x <- models[[model]]
            restricted <- model %in% positive
            held <- lapply(folds, function(f) fit_profile(f$train, x, observed, restricted))
            loss <- vapply(seq_along(folds), function(i) {
                quadratic(held[[i]]$fitted - observed, folds[[i]]$test)
            }, 0)
            fitted <- fit_profile(whole, x, observed, restricted)
            fit <- 1 - quadratic(observed - fitted$fitted, whole) / quadratic(observed, whole)
            key <- data.table(measure, contrast, model)
            results[[length(results)+1L]] <- cbind(key, cv = 1 - sum(loss) / sum(null), fit = fit)
            coefficients[[length(coefficients)+1L]] <- cbind(key, axis = colnames(x), coefficient = fitted$beta)
            fold_results[[length(fold_results)+1L]] <- cbind(key, chromosome = 1:19, prediction_error = loss,
                                              training_mean_error = null, weight = vapply(folds, "[[", 0, "test_weight"))
        }
    }
    if (measure == "scores") write_precise(rbindlist(results), file.path(out,"score_alternatives.tsv"))
    cat(measure, "complete at", length(results), "models\n")
}
summary <- rbindlist(results)
print(summary[contrast %in% c("controlAge","adult") & model %in% c("normal","static_plus_all")])
write_precise(summary, file.path(out, "alternatives.tsv"))
write_precise(rbindlist(coefficients), file.path(out, "alternative_coefs.tsv"))
write_precise(rbindlist(fold_results), file.path(out, "alternative_folds.tsv.gz"))
saveRDS(designs, file.path(out, "alternative_designs.rds"))
cat("Saved held-out performance and fitted reference weights in", out, "\n")
