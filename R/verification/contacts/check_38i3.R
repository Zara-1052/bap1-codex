# Rscript verification/contacts/check_38i3.R
# Earlier HiGHS defaults with presolve. Apply the original solver limit
# 3e-6 to the attained objective. Record iterations but do not require
# identical optimizer paths for independent floating point designs.
source("verification/contacts/compare.R")
summary <- fread("38_gene_contacts/tables/lp_endpoints.tsv")
folder <- "38_gene_contacts/historical/presolve"
original <- fread("../investigations/gene_contacts/results/scale_joint.tsv.gz")[
    assignment == 0L & stage == "adult" & population == "all" & omitted == 0L]
labels <- c("reference", "local", "mark")
expected <- melt(original, id.vars = labels, measure.vars = c("joint_high", "joint_low"),
                 variable.name = "endpoint", value.name = "measured")
checks <- list()
steps <- list()
for (method_name in c("highs", "highs-ipm")) {
    new <- fread(file.path(folder, paste0(method_name, ".tsv")))
    stopifnot(nrow(new) == 32L, all(new$success))
    checks[[method_name]] <- check_columns(new, expected, paste(method_name, "observed objectives"),
        c(labels, "endpoint"), tolerance = 3e-6)
    prior <- summary[method == method_name]
    checks[[paste(method_name, "skipped")]] <- check_columns(new, prior, paste(method_name, "presolve change"),
        c(labels, "endpoint", "method"), fields = c("measured", "analytical"), tolerance = 3e-6)
    steps[[method_name]] <- merge(new, prior[, .(reference, local, mark, endpoint, iterations_off = iterations,
        measured_off = measured)], by = c(labels, "endpoint"))
    if (method_name == "highs-ipm") {
        lines <- readLines("../investigations/gene_contacts/logs/joint_ipm.log")
        old <- grep("^interior point Optimization terminated successfully", lines, value = TRUE)
        stopifnot(length(old) == 8L)
        first <- new[seq_along(old)]
        first[, original_iterations := as.integer(sub(".*Optimal\\) ([0-9]+) .*", "\\1", old))]
        write_precise(first, "verification/contacts/38i3_interrupted.tsv")
    }
}
write_precise(rbindlist(steps), "verification/contacts/38i3_presolved.tsv")
write_comparisons(checks, "38i3_earlier_limits.tsv")
