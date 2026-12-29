# 38_gene_contacts/section_38i2_dual.R
# Do the limits from increment allocation also solve the dual problem?
# Unit  adult pooled gap for one measured quantity and ranking
# Inputs  38g2 frozen weights, 38f1 measured positions, NumPy RNG and HiGHS
# Outputs  tables/scale_dual.tsv, dual_synthetic.tsv and tied_draws.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38i2_dual.R
#
# The tied-input experiment checks the algorithm. All estimates about the
# biology use the actual genomic data in the first two blocks.

source("38_gene_contacts/joint_limits.R")
out <- gene_table_dir
data <- scale_materials()
frozen <- readRDS(file.path(out, "scale_weights.rds"))
readouts <- c("H", "F", "T", "S")
seed <- 39017L

# 38i.5  Read the profile in descending order --------------------------------
# Assign a single price per unit of between-gene contrast. The best
# remaining choices at that price have positive surplus. The minimum over
# prices is the exact upper bound for the constrained within-gene contrast.
dual_maximum <- function(control, w, target) {
    i <- order(-control)
    differences <- -diff(control[i])
    active <- which(differences > 0)
    weighted <- apply(w[i, ], 2, cumsum)[active, ] * differences[active]
    cost <- weighted[, 1]
    benefit <- weighted[, 2]
    objective <- function(price) price * target + sum(pmax(benefit - price * cost, 0))
    # Expand a bracket until the convex objective is no smaller farther out.
    limit <- 1
    while (objective(-2 * limit) < objective(-limit) || objective(2 * limit) < objective(limit)) {
        limit <- limit * 2
        if (!is.finite(limit)) stop("Could not bracket the dual minimum.")
    }
    optimize(objective, c(-2 * limit, 2 * limit), tol = 1e-12)$objective
}

# 38i.6  Hold the measured between-gene contrast fixed -----------------------
# Reuse the exact stored tail memberships. Restrict the within-gene gap
# to the highest fifth for the second calculation, then normalize again.
rows <- list()
for (score in two_scores) {
    q <- frozen[reference == score]
    stopifnot(identical(q[, ..scale_keys], data$bins[, ..scale_keys]))
    for (local in c("all", "top")) {
        weights <- as.matrix(q[, .(between, within)])
        if (local == "top") {
            weights[weights[, "between"] <= 0, "within"] <- 0
            weights[, "within"] <- weights[, "within"] / sum(pmax(0, weights[, "within"]))
        }
        for (mark in readouts) {
            x <- rowMeans(data$dna[[mark]][, 9:12])
            y <- rowMeans(data$dna[[mark]][, 13:16])
            result <- joint_limits(x, y, weights)
            if (result$between_feasible) {
                high <- dual_maximum(x, weights, result$m_between)
                low <- -dual_maximum(x, cbind(weights[, 1], -weights[, 2]), result$m_between)
                stopifnot(abs(result$joint_high - high) <= 1e-7, abs(result$joint_low - low) <= 1e-7)
                set(result, j = "dual_joint_high", value = high)
                set(result, j = "dual_joint_low", value = low)
            }
            rows[[paste(score, local, mark)]] <- cbind(reference = score, local = local, mark = mark, result)
            cat(score, local, mark, "minimum and maximum", result$joint_low, result$joint_high, "\n")
        }
    }
}
write_precise(rbindlist(rows, fill = TRUE), file.path(out, "scale_dual.tsv"))

# 38i.7  Test tied inputs in the original profile coordinates ----------------
# The historical generator used NumPy's default engine. Keep that engine
# for the draws only. Center both weight columns, construct a feasible
# nondecreasing curve and enforce the limits on consecutive values in R.
np <- reticulate::import("numpy", convert = FALSE)
rng <- np$random$default_rng(seed)
optimizer <- reticulate::import("scipy.optimize", convert = FALSE)
draws <- checks <- list()
for (n in c(15L, 60L, 90L)) for (trial in 1:24) {
    x <- sort(as.numeric(array_from_file(rng$integers(0L, 50L, size = n))))
    initial <- array_from_file(rng$normal(size = reticulate::tuple(n, 2L)))
    w <- sweep(initial, 2, colMeans(initial), "-")
    slopes <- as.numeric(array_from_file(rng$random(n - 1L)))
    y <- cumsum(c(0, slopes * diff(x)))
    draws[[paste(n, trial)]] <- list(x = x, initial = initial, w = w, slopes = slopes, y = y)
    result <- joint_limits(x, y, w)
    stopifnot(result$joint_feasible)
    # 0 <= g[i+1]-g[i] <= x[i+1]-x[i], with g in [0,100].
    step <- diff(diag(n))
    lhs <- rbind(step, -step)
    rhs <- c(diff(x), rep(0, n - 1L))
    for (sign in c(-1, 1)) {
        key <- if (sign == -1) "joint_high" else "joint_low"
        fit <- optimizer$linprog(sign * w[, 2], A_ub = lhs, b_ub = rhs,
            A_eq = t(w[, 1]), b_eq = list(result$m_between), bounds = list(0, 100),
            method = "highs", options = list(threads = 1L))
        if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
        direct <- sign * reticulate::py_to_r(fit$fun)
        difference <- direct - result[[key]]
        if (abs(difference) > 1e-7) stop("Tied calculation differed at ", n, " trial ", trial, " ", key)
        checks[[paste(n, trial, key)]] <- data.table(n = n, trial = trial, endpoint = key,
            direct = direct, increments = result[[key]], error = difference, ties = sum(diff(x) == 0))
    }
}
comparison <- rbindlist(checks)
print(comparison[, .(tests = .N, max_error = max(abs(error))), by = n])
saveRDS(draws, file.path(out, "tied_draws.rds"))
write_precise(comparison, file.path(out, "dual_synthetic.tsv"))
cat("Saved the measured dual analysis and", nrow(comparison), "algorithm checks in", out, "\n")
