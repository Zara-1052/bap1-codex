# 38_gene_contacts/section_38i1_joint_curve.R
# Could one nondecreasing response curve explain both observed gaps?
# Unit  a 5 kb control value and signed weights at two scales
# Inputs  measured 38f positions and 38g rankings. The installed HiGHS solver
# checks both endpoints for the complete, pooled adult profiles.
# Outputs  tables/scale_{joint,ipm}.tsv.gz, *_range.tsv and lp_endpoints.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38i1_joint_curve.R
#
# The proposed curve preserves order and cannot expand any gap, measured
# in points. This is a test of one model of the measured 5 kb summaries.
# It cannot reject a separate curve per cell type, locus or starting state.

source("38_gene_contacts/joint_limits.R")
out <- gene_table_dir
data <- scale_materials()
scores <- c("ac20", "P21ratio")
readouts <- c("H", "F", "T", "S")
ages <- c(P12 = 1L, adult = 9L)
solvers <- c(scale_joint = "highs", scale_ipm = "highs-ipm")
print(reticulate::py_to_r(reticulate::import("scipy", convert = FALSE)[["__version__"]]))

# 38i.1  Follow the P20 ranking in adult 5hmCG ------------------------------
# Match the mutant gap between genes exactly. Then check how large the
# gap between positions in the same genes can be under the common curve.
weights <- joint_weights(data$bins, "ac20", "all")
control <- rowMeans(data$dna$H[, 9:12])
mutant <- rowMeans(data$dna$H[, 13:16])
segments <- increments(control, weights)
example <- joint_limits(control, mutant, weights, segments)
print(example)
print(head(segments))
cat("Measured within-gene gap", example$m_within, "versus upper limit", example$joint_high, "\n")

# 38i.2  Test a fixed mark, age and assignment ------------------------------
# Assignment 0 averages each genotype over four pools. Adult assignments
# 1–4 are separate sex and batch contrasts. Young pools are never paired
# across genotypes using fictitious batch labels.
one_profile <- function(x, group_start, assignment) {
    control <- group_start + 0:3
    mutant <- control + 4L
    if (assignment == 0L) return(list(x = rowMeans(x[, control]), y = rowMeans(x[, mutant])))
    list(x = x[, control[assignment]], y = x[, mutant[assignment]])
}
profile_limits <- function(rows, w, labels, dna) {
    records <- diagnostic <- list()
    for (mark in readouts) for (age in names(ages)) {
        values <- dna[[mark]][rows$index, , drop = FALSE]
        assignments <- if (labels$omitted == 0L && age == "adult") 0:4 else 0L
        for (j in assignments) {
            pair <- one_profile(values, ages[[age]], j)
            steps <- increments(pair$x, w)
            solution <- joint_limits(pair$x, pair$y, w, steps)
            check <- labels$omitted == 0L && labels$population == "all" &&
                     age == "adult" && j == 0L && solution$between_feasible
            key <- paste(mark, age, j)
            info <- cbind(labels, stage = age, mark = mark, assignment = j, lp = check)
            if (check) {
                for (solver in solvers) {
                    endpoints <- check_endpoints(steps, solution, solver)
                    diagnostic[[paste(key, solver)]] <- cbind(info, endpoints)
                    print(endpoints)
                }
            }
            records[[key]] <- cbind(info, solution)
        }
    }
    list(estimates = rbindlist(records), checks = rbindlist(diagnostic))
}

# 38i.3  Recreate the tails and weights after omitting a chromosome ---------
# The dense alternative retains bins with at least 25 common CpGs and
# still requires six bins. It was measured only on the complete autosomes.
results <- diagnostics <- memberships <- list()
for (score in scores) for (local in c("all", "top")) for (population in c("all", "dense")) {
    omissions <- if (population == "all") 0:19 else 0L
    scope <- if (population == "all") "all" else "many_CGs"
    for (omitted in omissions) {
        rows <- scale_population(data$bins, scope, omit = omitted)
        w <- joint_weights(rows, score, local)
        key <- paste(score, local, population, omitted)
        labels <- data.table(reference = score, population = population, local = local, omitted = omitted,
            bins = nrow(rows), genes = uniqueN(rows$gene))
        # Store selected identity separately from the dense numeric vectors.
        memberships[[key]] <- list(labels = labels, index = rows$index, between = sign(w[, 1]), within = sign(w[, 2]))
        measured <- profile_limits(rows, w, labels, data$dna)
        results[[key]] <- measured$estimates
        if (nrow(measured$checks)) diagnostics[[key]] <- measured$checks
        cat(key, nrow(rows), "positions\n")
    }
}
all <- rbindlist(results)
checks <- rbindlist(diagnostics)
saveRDS(memberships, file.path(out, "joint_memberships.rds"))
write_precise(checks, file.path(out, "lp_endpoints.tsv"))

# 38i.4  Compare estimates to the allowable range across omissions ----------
# "Interaction" here subtracts between from within, at one age. In 38g and
# 38h it means adult minus P12. Skip conditional bounds where any omission
# already rules out the first contrast.
range_by_omission <- function(x) {
    stopifnot(all(x$omitted == 0:19))
    between <- x$m_between - x$c_between
    within <- x$m_within - x$c_within
    terms <- list(affine_error = x$m_within - x$affine_prediction,
                  interaction = within - between, between = between, within = within)
    if (all(x$between_feasible)) terms <- c(list(above = x$above, below = x$below), terms)
    rbindlist(lapply(terms, function(z) as.data.table(as.list(genomic_interval(z)))), idcol = "quantity")
}
summary <- all[population == "all" & assignment == 0, range_by_omission(.SD),
               by = .(reference, local, stage, mark)]
print(summary[reference == "ac20" & stage == "adult" & quantity %in% c("above", "below")])
# Both archives store the analytical solution. They differ only in which
# external solver checks it. Preserve the two endpoint logs separately.
for (label in names(solvers)) {
    checked <- checks[method == solvers[[label]]]
    stopifnot(nrow(checked) == 2L * sum(all$lp), all(abs(checked$error) <= 3e-6))
    write_precise(all, file.path(out, paste0(label, ".tsv.gz")))
    write_precise(summary, file.path(out, paste0(label, "_range.tsv")))
}
cat("Saved", nrow(all), "analytical solutions and", nrow(checks), "LP endpoints in", out, "\n")
