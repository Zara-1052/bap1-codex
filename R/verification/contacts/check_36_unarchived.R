# Additional comparison with fresh isolated runs. These particular
# predictions were not published in the source TSVs. Check all finite
# forecasts at 1e-8 absolute, plus 1e-10 relative for larger values. The
# operations include independent standardization and ridge normal equations.
source("verification/contacts/architecture.R")
source("shared/formats.R")
reticulate::source_python("verification/contacts/replay_36_models.py")
old <- source_fits("../investigations/architecture","/data2/codex/work")
current <- readRDS(file.path(tables36,"all_reference_predictions.rds"))
k5 <- fread(file.path(tables36,"chd4_forecasts.tsv.gz"))
tests <- list()
for (id in c(names(current), grep("_(start|plus)$", names(k5), value=TRUE))) {
    values <- if (id %in% names(current)) current[[id]] else k5[[id]]
    stopifnot(id %in% names(old), length(values) == length(old[[id]]))
    tests[[id]] <- check_columns(list(prediction = values),list(prediction = c(old[[id]])),
                                  id, tolerance = 1e-8, relative = 1e-10)
}
alternate <- fread(file.path(tables36,"match_opportunities.tsv.gz"))
tests$opportunities <- check_columns(alternate, old$decisions, "all proposals",
           keys = c("form","chrom","gain_idx","loss_idx"), tolerance = 1e-11)
for (file in c("chd4_explain.tsv","chd4_split.tsv","chd4_rotations.tsv","reference_models.tsv")) {
    original <- fread(file.path(original36,file))
    fresh <- old[[paste0("summary_",file)]]
    tests[[file]] <- check_columns(fresh, original, paste("replayed", file),
              tolerance = 1e-12, relative = 5.1e-11, exact = c("n","positive_chr","n_abs_ge","draws"))
}
write_comparisons(tests,"36_unarchived.tsv")
