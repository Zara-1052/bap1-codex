source("verification/contacts/architecture.R")
checks <- lapply(c("chd4_explain.tsv","chd4_split.tsv","chd4_rotations.tsv"), verify_architecture)
predictions <- fread(file.path(tables36,"chd4_forecasts.tsv.gz"))
metrics <- fread(file.path(tables36,"chd4_explain.tsv"))
for (i in seq_len(nrow(metrics))) {
    label <- paste(metrics$background[i], metrics$model[i], sep = "_")
    y <- predictions$hmc
    old <- predictions[[paste0(label, "_start")]]
    new <- predictions[[paste0(label, "_plus")]]
    gain <- sum((y-old)^2 - (y-new)^2)/sum((y-mean(y))^2)
    stopifnot(abs(gain - metrics$gain[i]) < 1e-12)
}
write_comparisons(checks, "36k5.tsv")
