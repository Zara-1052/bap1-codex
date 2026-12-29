# 38_gene_contacts/joint_limits.R
# Can one nondecreasing curve with slope at most one reproduce two gaps?
# Inputs are measured control values x and a two-column contrast matrix w.
# The first column compares genes and the second compares positions.
source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")

# A constant cancels in either contrast. For each gap in sorted controls,
# sum the signed weights above the gap and multiply by the control increment.
# An increment in the fitted curve can retain any fraction from 0 to 1.
increments <- function(x, w) {
    stopifnot(ncol(w) == 2L, nrow(w) == length(x), max(abs(colSums(w))) < 1e-9)
    index <- order(x)
    jump <- diff(x[index])
    survival <- -apply(w[index, ], 2, cumsum)[-length(x), ]
    survival[abs(survival) < 1e-12] <- 0
    steps <- jump * survival
    stopifnot(max(abs(colSums(steps) - crossprod(x, w))) < 1e-9)
    steps
}

# Maximize the within-gene gap at the specified between-gene gap.
# Reflect segments with negative first coordinate and move the origin.
# A zero first coordinate is unconstrained. Among remaining increments,
# choose the greatest within-gene effect per unit of between-gene effect.
maximum_within <- function(steps, required) {
    negative <- steps[, 1] < 0
    initial <- colSums(steps[negative, , drop = FALSE])
    steps[negative, ] <- -steps[negative, , drop = FALSE]
    free <- steps[, 1] == 0
    best_free <- initial[2] + sum(pmax(steps[free, 2], 0))
    between <- steps[!free, 1]
    within <- steps[!free, 2]
    remaining <- required - initial[1]
    if (remaining < -1e-9 || remaining > sum(between) + 1e-9) return(NA_real_)
    index <- order(-(within / between))
    cost <- between[index]
    used <- c(0, head(cumsum(cost), -1L))
    take <- pmin(1, pmax(0, (remaining - used) / cost))
    stopifnot(abs(initial[1] + sum(take * cost) - required) < 2e-9)
    unname(best_free + sum(take * within[index]))
}

# Evaluate the two one-dimensional bounds first. If the first contrast
# alone is infeasible there is no conditional interval for the second.
joint_limits <- function(x, y, w, steps = increments(x, w)) {
    control <- as.vector(crossprod(x, w))
    mutant <- as.vector(crossprod(y, w))
    between <- single_bound(x, w[, 1])
    within <- single_bound(x, w[, 2])
    high <- maximum_within(steps, mutant[1])
    reflected <- cbind(steps[, 1], -steps[, 2])
    low <- -maximum_within(reflected, mutant[1])
    feasible <- between[1] - 1e-9 <= mutant[1] && mutant[1] <= between[2] + 1e-9
    stopifnot(feasible == (is.finite(high) && is.finite(low)))
    if (feasible) {
        stopifnot(within[1] - 1e-8 <= low, low <= high + 1e-8, high <= within[2] + 1e-8)
    }
    data.table(c_between = control[1], m_between = mutant[1], c_within = control[2], m_within = mutant[2],
        base_low = between[1], base_high = between[2], low = within[1], high = within[2],
        between_feasible = feasible, joint_low = low, joint_high = high,
        above = mutant[2] - high, below = low - mutant[2],
        joint_feasible = feasible && low - 1e-8 <= mutant[2] && mutant[2] <= high + 1e-8,
        affine_prediction = if (abs(control[1]) > 1e-10) mutant[1] / control[1] * control[2] else NA_real_)
}

# Restrict only the within-gene comparison in the top analysis. Keep all
# high and low genes for the between comparison at either local scope.
joint_weights <- function(rows, score, local) {
    ranks <- rank_positions(rows, score)
    profiles <- scale_weights(ranks)
    between <- profiles$between[, "contrast"]
    within <- profiles$within[, "contrast"]
    if (local == "top") {
        within[between <= 0] <- 0
        within <- within / sum(within[within > 0])
    }
    cbind(between, within)
}

# The optional external optimizer checks the two endpoints as linear
# programs. The scientific model, coefficients, constraint and comparisons
# all appear here. HiGHS minimizes, so negate the objective for a maximum.
check_endpoints <- function(steps, solution, method) {
    optimizer <- reticulate::import("scipy.optimize", convert = FALSE)
    required <- solution$m_between
    checks <- list()
    for (sign in c(-1, 1)) {
        key <- if (sign == -1) "joint_high" else "joint_low"
        fit <- optimizer$linprog(sign * 1e6 * steps[, 2], A_eq = t(1e6 * steps[, 1]),
            b_eq = list(1e6 * required), bounds = list(0, 1), method = method,
            options = list(presolve = FALSE, threads = 1L))
        if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
        point <- sign * reticulate::py_to_r(fit$fun) / 1e6
        expected <- solution[[key]]
        checks[[key]] <- data.table(method = method, endpoint = key, measured = point,
            analytical = expected, error = point - expected, iterations = reticulate::py_to_r(fit$nit))
        if (abs(point - expected) > 3e-6) { print(checks[[key]]); stop("LP disagreement") }
    }
    rbindlist(checks)
}
