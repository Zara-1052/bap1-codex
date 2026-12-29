# Rscript verification/contacts/check_33g3.R
# Require one parent per retained position and unchanged library order.
# 1e-12 covers accumulated double roundoff in the independent recount.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "33_compartments/tables"
source <- "../investigations/contacts"
cache <- "/data2/codex/work/retained/contacts/trans"
tests <- list()
for (file in c("replicates","pure_early")) {
    x <- readRDS(file.path(out, "trans", paste0(file, ".rds")))
    prior <- read_parquet(file.path(cache, paste0(file, ".parquet")))
    stopifnot(identical(names(x), names(prior)))
    tests[[file]] <- check_columns(x, prior, file, exact = c("chrom", "b100"), tolerance = 1e-12)
}
columns <- c("chrom","b100","transA_WT","transA_KO","dTransA_KO")
earlier <- fread(file.path(source, "source/panel_I_original.csv"), select = columns)
actual <- readRDS(file.path(out,"trans/original.rds"))
tests$panel <- check_columns(actual, earlier, "4I", c("chrom","b100"), tolerance = 1e-12)
both <- merge(actual, earlier, by = c("chrom","b100"), suffixes = c(".R", ".source"))
table <- rbindlist(lapply(c("WT","KO"), function(group) {
    observed <- both[[paste0("transA_", group, ".R")]]
    prior <- both[[paste0("transA_", group, ".source")]]
    error <- abs(observed - prior)
    data.table(group = if (group == "WT") "ctrl" else "mut", loci = nrow(both), n_match = sum(is.finite(error)),
          max_abs_error = max(error), mean_abs_error = mean(error), r = cor(observed, prior))
}))
write_precise(table, "verification/contacts/33g3_diagnostics.tsv")
tests$diagnostics <- check_columns(table, fread(file.path(source, "results/trans_original_reproduction.tsv")),
               "4I residuals", "group", tolerance = 1e-14, exact = c("loci", "n_match"))
write_comparisons(tests, "33g3.tsv")
