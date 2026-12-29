# Rscript verification/contacts/check_35c.R
# Use the verified 34k1 regression and chromosome-resampling criteria.
# Recover support directly from the five retained panel matrices.
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(35)
source("verification/contacts/axis_comparison.R")
source("35_partners/equal_distances.R")
out <- "35_partners/tables"
selected <- strsplit(Sys.getenv("MIRROR_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
ids <- list(models = c("analysis","outcome","model"),gain = c("analysis","outcome","model1","model2"),
            corr = c("analysis","outcome","predictor"))
checks <- list()
for (name in selected) {
    inputs <- readRDS(file.path(out,"mirror",paste0(name,"_design.rds")))
    reference <- as.data.table(read_parquet(file.path(restored,paste0("mirror_",name,".parquet")),
                                             paste0("n_",names(bands))))
    old <- data.table("100_200" = reference$n_100_200 >= 3,"225_500" = reference$n_225_500 >= 6,
                      "525_1000" = reference$n_525_1000 >= 10,"1025_2000" = reference$n_1025_2000 >= 20)
    old[, eligible := Reduce("&", .SD)]
    checks[[name]] <- check_columns(inputs$support,old,paste(name,"counts"))
    for (type in names(ids)) {
        file <- paste0("mirror_",type,"_",name,".tsv")
        checks[[file]] <- check_axis_table(file,ids[[type]],folder = out)
    }
}
suffix <- if (length(selected) == nrow(panels)) "" else paste0("_",selected[1L])
write_comparisons(checks,paste0("rebuilt/35c",suffix,".tsv"))
