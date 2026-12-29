# Rscript verification/contacts/check_66q45.R
# Compare all historical state categories and per-group denominators.
# Check the fitted 95% band, plotted counts and density normalization.
source("verification/contacts/compare.R")
out <- "66_noncg/tables/legacy56"
official <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
        "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
earlier <- fread(file.path(official,"56_mecp2_peak_chromatin_summary.tsv"))
both <- fread(file.path(out,"chromatin_summary.tsv"))
states <- fread(file.path(out, "chromatin_context.tsv.gz"))
checks <- list(check_columns(both[coordinates == "original"],earlier, "original chromatin",c("peak_class","chromatin_state"),
                    tolerance = 1e-12, exact = "n"))
print(states[, .(n = .N, changed = sum(chromatin_state != chromatin_state_bed)), by = peak_class])
x <- fread(file.path(out,"plot_regression.tsv"))
peak <- readRDS(file.path(out,"measured.rds"))
d <- peak[is.finite(Fold) & is.finite(cg_mc_log2fc)]
beta <- cov(d$cg_mc_log2fc,d$Fold) / var(d$cg_mc_log2fc)
mu <- mean(d$cg_mc_log2fc)
fit <- mean(d$Fold) + beta * (x$cg_mc_log2fc - mu)
se <- sqrt(sum(d$residual^2) / (nrow(d)-2) *
          (1 / nrow(d) + (x$cg_mc_log2fc - mu)^2 / sum((d$cg_mc_log2fc - mu)^2)))
half <- qt(.975, nrow(d)-2) * se
checks$line <- check_columns(x, data.table(fit,lwr=fit-half,upr=fit+half), "manual confidence band", tolerance = 1e-11)
all_levels <- fread(file.path(out, "plot_levels.tsv.gz"))
stopifnot(nrow(all_levels) == 2L * nrow(d[mecp2_class != "Not Significant"]))
density <- fread(file.path(out,"plot_density.tsv"))
mass <- density[, .(n = .N, support = diff(range(x)),
            area = sum(diff(x)*(head(density,-1)+tail(density,-1))/2)), by = group]
stopifnot(nrow(mass) == 2L, all(mass$n == 512L), all(mass$area > .98 & mass$area < 1.02))
print(mass)
write_comparisons(checks,"66q45.tsv")
