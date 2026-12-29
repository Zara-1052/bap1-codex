# 37_nuclear/history_overlap.R
# Compare conditional rankings of two independent normal histories.
source("shared/decimal_input.R")
source("37_nuclear/normal_history.R")

# Match the arithmetic of the historical fit close to its stopping rule.
# Check the double-precision elementwise log against its direct R value.
history_log2 <- function(x) {
    np <- reticulate::import("numpy", convert = FALSE)
    value <- array_from_file(np$log2(np$array(x)))
    stopifnot(max(abs(value - log2(x))) < 1e-12)
    value
}

# Starting with the opposite endpoints, add the ranking study's signal
# strength, sequence, a third ChIP study, and reference cell profiles.
history_terms <- function(target) {
    opposite <- if (target == "Frank") c("base4","base8","base14") else c("raw7","base8","raw60")
    strength <- c(opposite, paste0(target, "_strength"))
    sequence <- c(strength, "distance", "nCG", "GC")
    third <- c(sequence, "Laas", "Laas_strength", "Laas_input")
    lineage <- c("P07_prog", "P07_diff", "P07_mature", "P14_diff", "P14_mature", "P63_mature")
    background <- c("P07_other", "P14_other", "P63_other")
    list(raw = character(), opposite = opposite, endpoint_strength = strength, sequence = sequence,
         third_chromatin = third, GC_states = c(third, lineage), other_cells = c(third, background),
         all_measured = c(third, lineage, background), GC_age_only = c(third, "P07_mature", "P14_mature", "P63_mature"))
}

# The penalty is 1e-5 times the squared coefficient norm, including the
# intercept. Here the likelihood is summed. In 37o the intercept was free.
# SciPy supplies L-BFGS-B. R specifies the model, its objective and gradient,
# the thresholds and both normalized weight vectors.
history_weights <- function(x, high, fields) {
    stopifnot(length(high) == nrow(x), !anyNA(high), any(high), any(!high))
    if (!length(fields)) return(list(a = high / sum(high), b = (!high) / sum(!high),
                      imbalance = NA_real_, coefficients = numeric(), iterations = 0L, gradient = NA_real_))
    np <- reticulate::import("numpy", convert = FALSE)
    scipy <- reticulate::import("scipy.optimize", convert = FALSE)
    logistic <- reticulate::import("scipy.special", convert = FALSE)$expit
    terms <- as.matrix(x[, ..fields])
    stopifnot(all(is.finite(terms)))
    raw <- np$asfortranarray(terms)
    center <- array_from_file(np$mean(raw, axis = 0L))
    spread <- array_from_file(np$std(raw, axis = 0L))
    stopifnot(all(spread > 0))
    standardized <- sweep(sweep(terms, 2L, center), 2L, spread, "/")
    design <- cbind(1, standardized, standardized^2)
    colnames(design) <- c("intercept", fields, paste0(fields, "^2"))
    z <- np$asfortranarray(design)
    y <- np$array(as.numeric(high))

    # Negative logistic log likelihood, then the quadratic penalty.
    objective <- function(beta) {
        eta <- np$matmul(z, beta)
        nll <- np$subtract(np$sum(np$logaddexp(0, eta)), np$matmul(eta, y))
        loss <- np$add(nll, np$multiply(1e-5, np$matmul(beta, beta)))
        residual <- np$subtract(logistic(eta), y)
        gradient <- np$add(np$matmul(z$T, residual), np$multiply(2e-5, beta))
        reticulate::tuple(loss, gradient)
    }
    fit <- scipy$minimize(objective, np$zeros(as.integer(ncol(design))), method = "L-BFGS-B", jac = TRUE,
                          options = reticulate::dict(ftol = 1e-13, gtol = 1e-8, maxiter = 1000L))
    if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
    beta <- setNames(array_from_file(fit$x), colnames(design))
    probability <- array_from_file(logistic(np$matmul(z, fit$x)))
    # Independent check of score and gradient against matrix algebra in R.
    grad <- as.vector(crossprod(design, plogis(design %*% beta) - high)) + 2e-5 * beta
    stopifnot(max(abs(grad - array_from_file(fit$jac))) < 1e-7)

    # Overlap weights emphasize sites compatible with either group.
    a <- (1 - probability) * high
    b <- probability * !high
    a <- a / sum(a)
    b <- b / sum(b)
    imbalance <- max(abs(crossprod(a - b, design)))
    if (imbalance > .001 || min(1 / sum(a^2), 1 / sum(b^2)) < 70) {
        stop("Poor overlap, maximum imbalance ", imbalance)
    }
    list(a = a, b = b, imbalance = imbalance, coefficients = beta, iterations = as.integer(reticulate::py_to_r(fit$nit)),
         gradient = max(abs(grad)))
}

# Paired sites and measurements in the exact order of the external scores.
# These functions reuse the primary P14 threshold and the original library
# identities. Context terms cross a printed boundary in repeat and split tests.
matched_input <- function(out, tracks, printed = FALSE) {
    panel <- fixed_timing("lineage", out, tracks)
    i <- which(panel$sites$d8 >= .15)
    if (printed) {
        scores <- as.data.table(tsv_decimal(file.path(out, "normal_lineage_scores_10g.tsv.gz")))
        control <- as.data.table(tsv_decimal(file.path(out, "history_access_controls_10g.tsv.gz")))
        stopifnot(identical(scores$source_index, control$source_index))
        properties <- cbind(scores, control[, .(distance, nCG, GC)])
        profiles <- control[, grep("^P", names(control)), with = FALSE]
    } else {
        saved <- readRDS(file.path(out, "history_context.rds"))
        properties <- saved$properties
        profiles <- saved$access
    }
    stopifnot(all(properties$source_index == panel$sites$source_index[i]))
    properties[, c("base4","base8","base14") := .(history_log2(d4 + .05), history_log2(d8 + .05), history_log2(d14 + .05))]
    properties[, c("raw7","raw60") := .(history_log2(Frank_P7 + .1), history_log2(Frank_P60 + .1))]
    log_access <- as.data.table(history_log2(as.matrix(profiles) + 1))
    setnames(log_access, names(profiles))
    list(sites = cbind(properties, log_access), access = profiles, signal = panel$signal[i, , drop = FALSE],
         dna = lapply(panel$dna, function(m) m[i, , drop = FALSE]))
}

# Compute the registered two chromatin contrasts on the same weights.
# For DNA, average each pool separately in the two tail groups.
history_libraries <- function(a, b, protein, dna, tracks, pools) {
    pos <- as.vector(crossprod(a, protein))
    neg <- as.vector(crossprod(b, protein))
    stopifnot(min(pos, neg) > 0, identical(colnames(protein), tracks$track))
    table <- data.table(tracks[c("mark","stage","track","condition","batch")],
                        high_mean = pos, low_mean = neg)
    whole <- copy(table)
    whole[, c("contrast", "method") := .(log2(pos / neg), "ratio")]
    typical <- copy(table)
    typical[, c("contrast", "method") := .(as.vector(crossprod(a - b, log2(protein + .25))), "average_log")]
    chemical <- rbindlist(lapply(names(dna), function(key) {
        x <- dna[[key]]
        stopifnot(identical(colnames(x), pools$sample_id))
        high <- as.vector(crossprod(a, x))
        low <- as.vector(crossprod(b, x))
        data.table(mark = key, stage = pools$stage, track = pools$sample_id, condition = pools$condition,
                   batch = as.character(pools$batch), high_mean = high, low_mean = low,
                   contrast = high - low, method = "mean")
    }))
    history_library_labels(rbind(whole, typical, chemical), pools)
}
