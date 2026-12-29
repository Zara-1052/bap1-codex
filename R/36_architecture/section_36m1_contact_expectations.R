# 36_architecture/section_36m1_contact_expectations.R
# How much contact should two loci share given their other contact opportunities?
# Unit  an eligible unordered pair of megabases and its distance stratum
# Inputs  36c1 common support and 36a2 first P13 control map
# Outputs  36_architecture/tables/{edges_*.rds,edge_support.tsv,
#          ipf_test.tsv,ipf_examples.rds,ipf_first.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36m1_contact_expectations.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/partner_fit.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "reference.rds"))
d <- grid[valid == TRUE]
first <- fread(file.path(out, "libraries.tsv"))$id[1L]
np <- reticulate::import("numpy", convert = FALSE)
rng <- np$random$default_rng(321L)

# 36m1.1  Check endpoint and band scaling using a known log-linear model -
# Use one all-pairs block for 19 nodes and multiple separation blocks
# for 40 nodes. Simulate counts a second time with Poisson variation.
# Fit the score equations independently by Newton steps, dropping the
# first node column to fix the otherwise unidentifiable global scale.
solver <- reticulate::import("scipy.optimize", convert = TRUE)
tests <- examples <- list()
for (n in c(19L,40L)) {
    i <- rep(1:(n - 1L), (n - 1L):1L)
    j <- sequence((n - 1L):1L, from = 2:n)
    strata <- if (n == 19L) rep(1L, length(i)) else pmin((j - i) %/% 5L, 6L) + 1L
    design <- cbind(diag(n)[i, ] + diag(n)[j, ], diag(max(strata))[strata, , drop = FALSE])
    effects <- array_from_file(rng$uniform(-.5, .5, ncol(design)))
    rate <- exp(drop(design %*% effects)) * 30
    cases <- list(exact = rate, poisson = as.numeric(array_from_file(rng$poisson(np$array(rate)))))
    for (case in names(cases)) {
        y <- cases[[case]]
        fit <- fit_contacts(i, j, strata, y, n, tolerance = 1e-10)
        x <- design[, -1L]
        beta <- c(numeric(n-1L), rep(log(30), max(strata)))
        for (step in 1:100) {
            expected <- exp(drop(x %*% beta))
            score <- crossprod(x, expected - y)
            if (max(abs(score)) < 1e-10) break
            beta <- beta - drop(solve(crossprod(x, x * expected), score))
        }
        newton_gap <- max(abs(fit$expected - expected))
        # The archived synthetic check used least squares on the moment
        # equations. Supply the residual and its Jacobian from R, then
        # compare that solver and the independent Newton estimate.
        equation <- function(b) drop(crossprod(x, exp(drop(x %*% b)) - y))
        jacobian <- function(b) crossprod(x, x * exp(drop(x %*% b)))
        start <- c(numeric(n-1L), rep(log(30), max(strata)))
        exact <- solver$least_squares(equation, start, jac = jacobian)
        stopifnot(exact$success)
        least_squares <- exp(drop(x %*% exact$x))
        gap <- max(abs(fit$expected - least_squares))
        stopifnot(gap < 1e-6, newton_gap < 1e-6)
        name <- paste(case, n)
        tests[[name]] <- data.table(case, bins = n, pairs = length(y), steps = fit$diagnostic$iter,
                   relative_margin_error = fit$diagnostic$error, max_count_error = gap, newton_gap = newton_gap)
        examples[[name]] <- list(y = y, design = x, beta = beta, iterative = fit$expected, newton = expected,
                                 least_squares = least_squares)
    }
}
print(rbindlist(tests))
write_precise(rbindlist(tests), file.path(out, "ipf_test.tsv"))
saveRDS(examples, file.path(out, "ipf_examples.rds"))

# 36m1.2  Exclude neighbors and undersized separation strata --------------
# Test near 2–9 Mb, distant ≥10 Mb, and trans separately. A cis block
# fixes the chromosome and separation. A trans block fixes the chromosome
# pair. Each retained block needs at least twelve possible region pairs.
packed <- contact_counts(first)
matrix <- unpack_map(packed, nrow(grid))
support <- measurements <- list()
for (channel in c("near","ultra","trans")) {
    edge <- contact_edges(d, channel)
    raw <- packed[edge$packed]
    direct <- matrix[cbind(d$idx[edge$i] + 1L, d$idx[edge$j] + 1L)]
    stopifnot(all(raw == direct))
    fit <- fit_contacts(edge$i, edge$j, edge$group, raw, nrow(d))
    stopifnot(all(is.finite(fit$score)))
    support[[channel]] <- data.table(channel, possible = edge$possible, omitted = edge$omitted,
                      retained = length(edge$i), strata = length(edge$group_codes))
    measurements[[channel]] <- cbind(channel = channel, sample = first, fit$diagnostic)
    print(head(data.table(chrom = d$chrom[edge$i], start = d$start[edge$i],
         partner_chrom = d$chrom[edge$j], partner_start = d$start[edge$j],
         observed = raw, expected = fit$expected, excess = fit$score)))
    saveRDS(edge, file.path(out, paste0("edges_", channel, ".rds")))
}
print(rbindlist(support))
write_precise(rbindlist(support), file.path(out, "edge_support.tsv"))
write_precise(rbindlist(measurements), file.path(out, "ipf_first.tsv"))
cat("Saved per-pair addresses, support and the first library check in", out, "\n")
