# Rscript verification/contacts/check_37s_math.R
# Locate the first arithmetic difference at the unprinted TSS covariate.
# Replay the same fits with both log2 implementations, reporting actual
# per-locus weight differences without altering the predeclared bound.
source("verification/contacts/compare.R")
source("37_nuclear/history_overlap.R")
out <- "37_nuclear/tables"
context <- readRDS(file.path(out, "history_context.rds"))
x <- context$properties
d <- fread("42_lineage/tables/distance_check.tsv.gz")[x$source_index + 1L]
stopifnot(all(d$center == x$center))
x[, c("base4","base8","base14") := .(history_log2(d4 + .05), history_log2(d8 + .05), history_log2(d14 + .05))]
x[, c("raw7","raw60") := .(history_log2(Frank_P7 + .1), history_log2(Frank_P60 + .1))]
profiles <- as.data.table(history_log2(as.matrix(context$access) + 1))
setnames(profiles, names(context$access))
sites <- cbind(x, profiles)
assignments <- readRDS(file.path(out, "normal_lineage_groups.rds"))
reference <- as.data.table(read_parquet("../investigations/nuclear/results/history_weights.parquet"))
distance <- data.table(source_index = x$source_index, center = x$center, distance_bp = d$distance_all,
                       standard = log2(d$distance_all), archival_kernel = history_log2(d$distance_all))
print(distance[, .(changed = sum(standard != archival_kernel), max_abs = max(abs(standard - archival_kernel)))])
write_precise(distance[standard != archival_kernel], "verification/contacts/37s_log2.tsv")
rows <- list()
for (name in c("Frank", "Zhao")) {
    other <- if (name == "Frank") "Zhao" else "Frank"
    g <- assignments[reference == name & rule == paste0("given_", other)]
    use <- which(g$value != 0L)
    high <- g$value[use] > 0
    z <- sites[use]
    for (spec in c("GC_states", "all_measured")) {
        gold <- reference[target == name & model == spec]
        stopifnot(all(z$source_index == gold$source_index))
        for (method in c("standard", "archival_kernel")) {
            history_log <- distance[[method]][use]
            z[, distance := history_log]
            fit <- history_weights(z, high, history_terms(name)[[spec]])
            delta <- abs(fit$a - gold$w_high) + abs(fit$b - gold$w_low)
            rows[[length(rows) + 1L]] <- data.table(target = name, model = spec, method,
                           iteration = fit$iterations, gradient = fit$gradient,
                           max_abs = max(delta), above_bound = sum(delta > 1e-10 + 1e-8 * (gold$w_high + gold$w_low)))
        }
    }
}
record <- rbindlist(rows)
print(record)
write_precise(record, "verification/contacts/37s_math.tsv")
