# Rscript verification/dna/geometry.R
source("verification/core/compare.R")
source("shared/formats.R")
dir <- "09_endpoint_effects/tables"
ref <- "../reviews/final/coordinates"
fresh <- readRDS(file.path(dir, "age_comparison.rds"))
old <- read_parquet(file.path(ref, "age_comparison.parquet"))
# The original accumulated double-precision percentages at up to 1.5M
# positions. The historical direct-mean check allowed 2e-7 percentage point.
# Apply it to all interval means. The 10 significant-digit summary allows
# 2e-8 point on contrasts and limits, including the independent regrouping.
metadata <- c("source_idx","chrom","start","end","a","b","center","group","width","selection","full_n","summit_n","covered")
fields <- setdiff(names(old), c(metadata, "Fold","FDR"))
records <- compare_tables(fresh[metadata], old[metadata], "positions")
values <- compare_tables(fresh[fields], old[fields], "cells", numeric_fields = fields, atol = 2e-7)
score <- compare_tables(fresh[c("Fold","FDR")],old[c("Fold","FDR")], "peak_scores",
                        numeric_fields = c("Fold","FDR"), atol = 1e-16, rtol = 8e-15)
stopifnot(identical(sign(fresh$Fold), sign(old$Fold)), all((fresh$FDR < .05) == (old$FDR < .05)))
support <- compare_tables(file.path(dir,"same_peak_support.tsv"),file.path(ref,"same_peak_support.tsv"),
                          "support",c("selection","group"))
effect <- read_tsv(file.path(dir,"same_peak.tsv"))
keys <- c("selection","mark","geometry","group","term")
estimates <- compare_tables(effect, file.path(ref,"same_peak.tsv"), "estimates",keys,
                  setdiff(names(effect),keys), atol = 2e-8)
# Recalculate age effects independently after first averaging all sites
# across peaks within each of the 16 libraries.
summary <- list()
for (age in c("P12","adult")) for (group in c("gain","loss","other")) {
  v <- fresh[fresh$covered & fresh$selection == age & fresh$group == group, ]
  for (k in c("mc","hmc","modc")) {
    changes <- sapply(c("full","summit"), function(band) {
      level <- colMeans(v[paste(band, k, 0:15, sep = "_")])
      pairs <- diff(colMeans(matrix(level, 4L)))[c(1,3)]
      expected <- effect[effect$selection == age & effect$group == group &
                         effect$mark == k & effect$geometry == band, ]
      stopifnot(max(abs(c(pairs, diff(pairs)) - expected$value[match(c("P12","adult","interaction"), expected$term)])) < 1e-8)
      unname(diff(pairs))
    })
    summary[[paste(age,group,k)]] <- data.frame(selection = age, group, metric = k, n = nrow(v),
                  full_age = changes[1], summit_age = changes[2], delta = changes[1] - changes[2])
  }
}
direct <- do.call(rbind, summary)
data.table::fwrite(direct, "verification/dna/paired_recheck.tsv", sep = "\t")
audit <- compare_tables(direct, file.path(ref,"paired_recheck.tsv"),"age_check",
               c("selection","group","metric"), c("full_age","summit_age","delta"), 2e-8)
save_comparison(rbind(records,values,score,support,estimates,audit), "verification/dna/geometry.tsv")
