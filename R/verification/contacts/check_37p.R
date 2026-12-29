# Rscript verification/contacts/check_37p.R
# Recalculate each coordinate from the original tables, with explicit
# inversion of the pseudocount in the external profile.
source("verification/contacts/compare.R")
out <- "37_nuclear/tables"
ref <- "../investigations/nuclear/results"
checks <- list()
x <- fread(file.path(ref, "lineage_timing_libraries.tsv.gz"))[
      score == "timing" & regime == "ctrl8_0.15" & stratified_by == "ctrl8" &
      mark %in% c("core_mc", "core_hmc", "core_sum")]
expected <- rbind(x[, .(track, mark, stage, condition, history = "earlier", value = avg_low, n = n_low)],
                  x[, .(track, mark, stage, condition, history = "later", value = avg_high, n = n_high)])
expected[, at := as.numeric(stage == "adult") + ifelse(condition == "control", -.095, .095)]
expected[, c("average", "x") := .(mean(value), at + seq(-.076, .076, length.out = 4L)), by = .(mark, history, at)]
checks$actual <- check_columns(fread(file.path(out, "trajectory_plot.tsv")), expected,
                               "absolute means", keys = c("track", "mark", "history"), tolerance = 1e-9)
reference <- fread(file.path(ref, "lineage_timing_balance.tsv.gz"))[
    regime == "ctrl8_0.15" & score == "timing" & stratified_by == "ctrl8" &
    measurement %in% c("ctrl4", "ctrl8", "ctrl14")]
reference[, age := as.integer(sub("^ctrl", "", measurement)) + 6L]
q <- rbind(reference[, .(age, history = "Later", signal = 2^avg_high - .05, n = n_high)],
           reference[, .(age, history = "Earlier", signal = 2^avg_low - .05, n = n_low)])
checks$normal <- check_columns(fread(file.path(out, "timing_plot_reference.tsv")), q,
                               "normal activity", c("age", "history"), tolerance = 1e-9)
b <- fread(file.path(ref, "strength_effects.tsv.gz"))[panel == "lineage" & mark == "ac" & method == "ratio" &
      startsWith(subset, "bin") & age %in% c("P12", "adult")]
b[, decile := as.integer(sub("bin", "", subset))]
checks$deciles <- check_columns(fread(file.path(out, "timing_plot_deciles.tsv")), b,
                               "deciles", c("decile", "age"), fields = c("delta", "lo", "hi", "n1", "n0"), tolerance = 1e-9)
c <- x[mark == "core_sum"]
c[, at := 3L * (stage == "adult") + as.integer(condition == "mutant")]
c[, c("x", "mean") := .(at + seq(-.22, .22, length.out = 4L), mean(contrast)), by = at]
checks$pools <- check_columns(fread(file.path(out, "timing_plot_pools.tsv")), c,
                            "center sum", "track", fields = c("x", "mean", "contrast", "at"), tolerance = 1e-9)
d <- fread(file.path(ref, "midpoint_effects.tsv.gz"))[panel == "lineage" & age == "adult" & method == "dna" &
    strength == "halves" & contrast == "strong_minus_weak" & adjustment %in% c("unweighted", "development") &
    mark %in% c("core_sum", "focal_hmc")]
d[, x := as.numeric(mark == "focal_hmc") + ifelse(adjustment == "unweighted", -.13, .13)]
checks$matched <- check_columns(fread(file.path(out, "timing_plot_matching.tsv")), d, "matching",
                     c("adjustment", "mark"), fields = c("x", "delta", "lo", "hi"), tolerance = 1e-8, relative = 1e-9)
write_comparisons(checks, "37p.tsv")
