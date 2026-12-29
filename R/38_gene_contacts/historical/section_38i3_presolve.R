# 38_gene_contacts/historical/section_38i3_presolve.R
# Does the earlier, slower optimization setting change either attainable limit?
# Unit  a constrained lower or upper limit on one pooled adult comparison
# Inputs  38f DNA and ranking tables, the 38i1 formulation, SciPy HiGHS
# Outputs  historical/presolve/{highs,highs-ipm}/ and corresponding TSVs
# Working directory  research/R. Rscript 38_gene_contacts/historical/section_38i3_presolve.R
#
# Historical comparison only. The first interior-point run stopped after
# eight successful subproblems. Here both methods run to completion in
# separate destinations, leaving the original interrupted log unchanged.

source("38_gene_contacts/joint_limits.R")
out <- "38_gene_contacts/historical/presolve"
methods <- strsplit(Sys.getenv("GENIC_SOLVERS", "highs,highs-ipm"), ",", fixed = TRUE)[[1]]
start <- as.integer(Sys.getenv("GENIC_FIRST_ENDPOINT", "1"))
stopifnot(all(methods %in% c("highs", "highs-ipm")), start %in% 1:32)
inputs <- scale_materials()
optimizer <- reticulate::import("scipy.optimize", convert = FALSE)

# The 4f6a04ef programs use HiGHS defaults for presolve. The historical
# IPM call also supplied a 100-second limit on each solver invocation.
# Save every subproblem and any failed parameter check independently.
for (method in methods) {
    folder <- file.path(out, method)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    options <- list(threads = 1L, presolve = TRUE)
    if (method == "highs-ipm") options$time_limit <- 100
    index <- 0L
    rows <- list()
    for (score in c("ac20", "P21ratio")) for (local in c("all", "top")) {
        w <- joint_weights(inputs$bins, score, local)
        for (mark in c("H", "F", "T", "S")) {
            x <- rowMeans(inputs$dna[[mark]][, 9:12])
            y <- rowMeans(inputs$dna[[mark]][, 13:16])
            components <- increments(x, w)
            allowed <- joint_limits(x, y, w, components)
            stopifnot(allowed$between_feasible)
            for (sign in c(-1, 1)) {
                key <- if (sign == -1) "joint_high" else "joint_low"
                index <- index + 1L
                path <- file.path(folder, sprintf("%02d.rds", index))
                if (index < start) {
                    row <- readRDS(path)
                    stopifnot(row$endpoint == key, row$reference == score, row$mark == mark,
                              row$local == local, row$method == method, row$success,
                              abs(row$measured - allowed[[key]]) <= 3e-6)
                } else {
                    elapsed <- system.time(fit <- optimizer$linprog(sign * 1e6 * components[, 2],
                        A_eq = t(1e6 * components[, 1]), b_eq = list(1e6 * allowed$m_between),
                        bounds = list(0, 1), method = method, options = options))
                    ok <- reticulate::py_to_r(fit$success)
                    value <- if (ok) sign * reticulate::py_to_r(fit$fun) / 1e6 else NA_real_
                    row <- data.table(reference = score, local = local, mark = mark, method = method,
                        endpoint = key, success = ok, measured = value, analytical = allowed[[key]],
                        error = value - allowed[[key]], iterations = reticulate::py_to_r(fit$nit),
                        seconds = elapsed[["elapsed"]], message = reticulate::py_to_r(fit$message))
                    saveRDS(row, path)
                    if (!ok || abs(row$error) > 3e-6) { print(row); stop("Solver disagreement.") }
                }
                rows[[index]] <- row
                cat(method, index, score, local, mark, key, row$measured, row$iterations, "iterations\n")
            }
        }
    }
    write_precise(rbindlist(rows), file.path(out, paste0(method, ".tsv")))
    cat("Saved", length(rows), "presolve-enabled endpoints for", method, "\n")
}
