# 32_promoters/section_32n1_inside_outside.R
# Does separating activity inside and outside a gene improve prediction without contacts?
# Unit  one primary promoter with candidate regions split by gene boundaries
# Inputs  32j whole, intragenic and extragenic features
# Outputs  32_promoters/tables/orientation_split_{gain,model}.tsv, orientation_split_predictions.rds
# Working directory  research/R. Rscript 32_promoters/section_32n1_inside_outside.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/promoter_models.R")
setDTthreads(1L)
out <- "32_promoters/tables"
directory <- file.path(out, "contacts")
d <- readRDS(feature_files(directory))
alternatives <- c(inside = "intragenic", outside = "extragenic")

# 32n1.1  The linear model can distinguish candidate context on its own ----
# Keep all regulatory activity, then add separate within- and outside-gene
# predictors evaluated on exactly the same training and test populations.
for (group in names(alternatives)) {
    subset <- readRDS(feature_files(directory, variant = alternatives[[group]]))
    stopifnot(identical(d$name, subset$name), identical(d$tss, subset$tss))
    fields <- grep("^linear_reg_", names(subset), value = TRUE)
    added <- subset[, ..fields]
    setnames(added, paste(group, fields, sep = "_"))
    d <- cbind(d, added)
}
d <- d[audit_primary == TRUE]
base <- c("local", "linear")
separate <- c(base, "inside", "outside")
both <- c("pref", "dyn")
models <- list(base = base, pref = c(base, "pref"), both = c(base, both), split = separate,
               split_preference = c(separate, "pref"), split_both = c(separate, both),
               body = c(separate, "body"), full = c(separate, "body", both))
pairs <- data.table(model1 = c("base","base","base","split","split","split","body"),
                    model2 = c("split","pref","both","split_preference","split_both","body","full"))
print(d[name == "Kirrel3", .(chrom, tss, adult_lfc, linear_reg_20_1000_sum,
                             inside_linear_reg_20_1000_sum, outside_linear_reg_20_1000_sum)])

# 32n1.2  Compare full and reserved chromosome tests independently ----------
gains <- fits <- predictions <- list()
for (phase in c("full","reserved")) {
    test <- predict_promoters(d, phase, groups = models)
    estimates <- test$predictions
    fit <- model_accuracy(estimates, names(models))
    change <- compare_predictions(estimates, pairs)
    gains[[phase]] <- cbind(change$changes, phase)
    fits[[phase]] <- cbind(fit, phase)
    predictions[[phase]] <- test
}
print(rbindlist(gains))
write_precise(rbindlist(gains), file.path(out, "orientation_split_gain.tsv"))
write_precise(rbindlist(fits), file.path(out, "orientation_split_model.tsv"))
saveRDS(predictions, file.path(out, "orientation_split_predictions.rds"))
cat("Saved models with the same distances and separate body candidates in", out, "\n")
