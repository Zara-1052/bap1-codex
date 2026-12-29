# Diagnose changes in tree routing by comparing every double before
# the first split. Retain IDs, ranks and the first affected coordinate.
source("verification/contacts/architecture.R")
source("shared/formats.R")
data <- readRDS(file.path(tables36, "regional_features.rds"))
design <- readRDS(file.path(tables36, "prediction_inputs.rds"))
reticulate::source_python("verification/contacts/architecture_inputs.py")
reference <- original_design("../investigations/architecture", "/data2/codex/work")
stopifnot(all(data$regions$idx == reference$idx))
inputs <- list()
for (k in names(design$columns)) {
    x <- design$columns[[k]]
    y <- reference[[paste0("input__",k)]]
    stopifnot(identical(dim(x),dim(y)))
    for (j in seq_len(ncol(x))) {
        inputs[[paste(k, colnames(x)[j])]] <- list(x = x[, j], y = y[, j])
    }
}
for (k in names(data$effects)) {
    for (term in names(data$effects[[k]])) {
        name <- paste(k,term,sep = "__")
        inputs[[name]] <- list(x = data$effects[[k]][[term]], y = c(reference[[name]]))
    }
}
rows <- rbindlist(lapply(names(inputs), function(key) {
    a <- inputs[[key]]$x
    b <- inputs[[key]]$y
    stopifnot(length(a) == length(b), all(is.na(a) == is.na(b)))
    changed <- which(a != b)
    i <- changed[1L]
    data.table(key, n = length(a), changed = length(changed), max_error = max(abs(a - b), na.rm = TRUE),
                rank_changed = sum(rank(a) != rank(b)), first_idx = data$regions$idx[i], R = a[i], prior = b[i])
}))
path <- file.path("verification/contacts", paste0("36g_design", Sys.getenv("CHECK_SUFFIX"), ".tsv"))
write_precise(rows, path)
print(rows[changed > 0])
# All raw validation columns, including both DNA outcomes used by the
# tree fits, must agree exactly after the compensated-sum replay.
required <- c(names(inputs)[seq_len(sum(vapply(design$columns, ncol, 1L)))],
              "fraction__adult","total__adult","hmc__adult","RNA_sum__adult")
stopifnot(all(rows[key %in% required, changed] == 0L))
cat("Saved direct model-input comparison at", path, "\n")
