# 39_contact_reviews/section_39h1_model_checks.R
# Does preserving both separation and contact opportunity recover known signals?
# Unit  a simulated unordered cis contact or one interchromosomal pixel
# Inputs  original PCG64 stream 137137, known effects and independent Poisson counts
# Outputs  39_contact_reviews/tables/{known_margins.tsv,known_trans.tsv,early_limit.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39h1_model_checks.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/histone_panels.R")
source("39_contact_reviews/pair_expectation.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
np <- reticulate::import("numpy", convert = FALSE)
rng <- np$random$default_rng(137137L)
sizes <- c(41L,46L,155L)
test_error <- function(x,y) max(abs(x-y))
by_gap <- function(m) {
    n <- nrow(m)
    vapply(0:(n-1L), function(k) {
        row <- seq_len(n-k)
        sum(m[cbind(row, row+k)])
    }, 0)
}

# 39h1.1  Compare the FFT count with direct enumeration -------------------
# These deliberately small matrices test the algorithm. The measured
# biological comparisons start in 39h2.
checks <- direct <- history <- list()
for (n in sizes) {
    panel <- array_from_file(rng$random(reticulate::tuple(n,5L))) > .4
    possible <- pair_counts_by_offset(panel)
    for (gap in 0:(n-1L)) {
        start <- seq_len(n - gap)
        count <- colSums(panel[start, , drop = FALSE] & panel[start+gap, , drop = FALSE])
        stopifnot(all(possible[gap+1L, ] == count))
    }
    weight <- array_from_file(rng$uniform(.1, 2, n))
    weight[seq.int(1L,n,by = 9L)] <- 0
    scale <- array_from_file(rng$uniform(.5,3,n))
    scale[1:4] <- 0
    offset <- abs(outer(seq_len(n),seq_len(n),"-"))
    for (band in c("short","long")) {
        inside <- if (band == "short") 0:(n-1L) %in% 4:11 else 0:(n-1L) >= 12L
        theta <- scale * inside
        exact <- outer(weight, weight) * matrix(theta[offset + 1L], n)
        row <- rowSums(exact)
        diagonal <- by_gap(exact)
        stopifnot(test_error(expected_margins(theta,weight),row) < 1e-8,
                  test_error(diagonal_products(weight) * theta,diagonal) < 1e-8)

        # 39h1.2  Preserve the initial failed update limit ----------------
        # Keep the numerical thresholds fixed. The longer cap allows a
        # sparse model to converge without changing the expectation.
        prior <- tryCatch(conditional_fit(diagonal, row, 1e-8, 500L), error = function(e) conditionMessage(e))
        history[[length(history)+1L]] <- data.table(n, band, failed = is.character(prior),
            error = if (is.character(prior)) prior else NA_character_)
        fit <- conditional_fit(diagonal, row, 1e-8)
        predicted <- outer(fit$weight,fit$weight) * matrix(fit$theta[offset+1L], n)
        expected <- drop(crossprod(fit$theta, diagonal_products(panel * fit$weight)))
        actual <- colSums((exact %*% panel) * panel) / 2
        stopifnot(all(abs(predicted - exact) <= 1e-8 + 1e-6 * exact),
                  all(abs(expected - actual) <= 1e-8 + 1e-6 * actual))
        checks[[length(checks)+1L]] <- cbind(n = n, band = band, fit$diagnostic,
                 row_error = test_error(rowSums(predicted),row), diagonal_error = test_error(by_gap(predicted),diagonal))
    }

    # 39h1.3  Observed contacts need not follow the fitted product model --
    observed <- array_from_file(rng$poisson(.8, size = reticulate::tuple(n,n)))
    observed[col(observed) - row(observed) < 4L] <- 0
    observed <- observed + t(observed)
    observed[4L, ] <- observed[, 4L] <- 0
    row <- rowSums(observed)
    diagonal <- by_gap(observed)
    fit <- conditional_fit(diagonal,row,1e-8)
    predicted <- outer(fit$weight,fit$weight) * matrix(fit$theta[offset+1L],n)
    stopifnot(all(abs(rowSums(predicted) - row) <= 1e-8 + 2e-8 * row),
              test_error(by_gap(predicted), diagonal) < 1e-8)
    checks[[length(checks)+1L]] <- cbind(n = n, band = "Poisson", fit$diagnostic,
              row_error = test_error(rowSums(predicted), row), diagonal_error = test_error(by_gap(predicted),diagonal))

    # 39h1.4  Trans contacts have two different endpoint populations ----
    m <- 13L
    a <- array_from_file(rng$poisson(.3,size = reticulate::tuple(n,m)))
    collapsed <- panel_codes(panel)
    code <- collapsed$code
    k <- nrow(collapsed$labels)
    pair <- outer(code, (code[seq_len(m)] - 1L) * k, "+")
    block <- matrix(contact_totals(c(a), c(pair), k*k), nrow = k)
    totals <- trans_reference(block,collapsed$labels,tabulate(code,k),tabulate(code[seq_len(m)],k))
    for (col in seq_len(ncol(panel))) {
        first <- panel[,col]
        second <- panel[seq_len(m), col]
        selected <- a[first,second]
        expected <- outer(rowSums(a),colSums(a)) / sum(a)
        actual <- c(sum(selected),length(selected)*mean(a),sum(expected[first,second]),length(selected))
        gap <- test_error(vapply(totals,function(x) x[col],0),actual)
        stopifnot(gap < 1e-8)
        direct[[length(direct)+1L]] <- data.table(n, col, gap)
    }
}
print(rbindlist(history))
print(rbindlist(checks))
write_precise(rbindlist(history), file.path(out,"early_limit.tsv"))
write_precise(rbindlist(checks), file.path(out,"known_margins.tsv"))
write_precise(rbindlist(direct), file.path(out,"known_trans.tsv"))
cat("Saved known-margin and sparse examples in", out, "\n")
