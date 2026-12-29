# Rscript verification/contacts/check_33i2.R
# Same as 32k. Allow 1e-9 absolute plus ten-place publication precision
# for ridge and tree predictions, exact counts and interval sign decisions.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
prior <- "../investigations/contacts/results"
paths <- list.files(prior, pattern = "^pc_(scores|model|coefficients|chrom|delta|early_measures)_")
stopifnot(length(paths) == 26L)
keys <- list(scores = c("chrom", "start"), model = c("cohort","model"),
             coefficients = c("model","chrom","coef"), chrom = c("model1","model2","chrom"),
             delta = c("model1","model2"), early = c("cohort","measurement"))
checks <- lapply(paths, function(path) {
    group <- strsplit(path, "_", fixed = TRUE)[[1]][2]
    key <- keys[[group]]
    x <- fread(file.path(out, path))
    y <- fread(file.path(prior, path))
    if (group == "delta") {
        v <- merge(x, y, by = key)
        for (field in c("delta_q2","p025","p975")) {
            stopifnot(all(sign(v[[paste0(field,".x")]]) == sign(v[[paste0(field,".y")]])))
        }
    }
    check_columns(x, y, path, keys = key, tolerance = 1e-9, relative = 5e-10,
                  exact = c("start","b100","n","chr","bins","p","chrom_better","chrom_total"))
})
write_comparisons(checks, "33i2.tsv")
