# 66_noncg/feature_tables.R
# Read only the requested columns from chromosome-specific Parquet files.
# Keep zero-based region rows in source order. Negative tile rows restart
# at -1 on each chromosome and must always be used with chromosome name.
source("shared/formats.R")
feature_directory <- "66_noncg/features"
feature_path <- function(ch) file.path(feature_directory, paste0(ch,".parquet"))
pilot_histones <- c("ac","me3","ub","atac","k4","k36me3","k27me1")
pilot_additional <- c("ring","k36me2","z","zac","zub")
pilot_predictors <- c("CAC","CAother","CA","CTC","CAG","CAT","CAA","CC","CT","CY","CH",
                      "CCC","CTA","CTG","CTT","CCA","CCG","CCT")

# Retain the single-precision handoff in the source tables and preserve
# nullable flags explicitly. All calculations take place before this step.
store_features <- function(d, path) {
    pa <- reticulate::import("pyarrow", convert = FALSE)
    np <- reticulate::import("numpy", convert = FALSE)
    pq <- reticulate::import("pyarrow.parquet", convert = FALSE)
    put <- function(x) {
        mask <- np$array(is.na(x))
        if (is.character(x)) return(pa$array(as.list(ifelse(is.na(x), "", x)), type = pa$string(), mask = mask))
        if (is.logical(x)) return(pa$array(np$array(!is.na(x) & x), type = pa$bool_(), mask = mask))
        if (is.integer(x)) return(pa$array(np$array(x, dtype = "int32"), mask = mask))
        stopifnot(is.double(x))
        pa$array(np$array(x, dtype = "float32"), mask = mask)
    }
    columns <- lapply(d, put)
    table <- pa$Table$from_arrays(unname(columns), names = as.list(names(columns)))
    pq$write_table(table, path, compression = "zstd")
    invisible(path)
}
typed_features <- function(d) {
    # pandas object columns with None arrive as lists. Explicitly
    # restore false/true/missing or character/missing values.
    flags <- c("cre","black","black_100k","cre_100k","signal_ok","core_cre","core_artifact")
    for (name in names(d)[vapply(d, is.list, TRUE)]) {
        if (name %in% flags) {
            values <- vapply(d[[name]], function(z) if (!length(z)) NA else as.logical(z), TRUE)
        } else {
            values <- vapply(d[[name]], function(z) if (!length(z) || is.na(z)) NA_character_ else as.character(z), "")
        }
        d[[name]] <- values
    }
    data.table::as.data.table(d)
}
read_features <- function(mark, columns = NULL, chromosomes = paste0("chr", 1:19)) {
    required <- if (is.null(columns)) NULL else unique(c("feature", columns))
    frames <- lapply(chromosomes, function(ch) {
        x <- typed_features(read_parquet(feature_path(ch), required))
        x[feature == mark]
    })
    d <- data.table::rbindlist(frames)
    if (mark != "tile" && "row" %in% names(d)) data.table::setorder(d, row)
    if (!is.null(columns)) d <- d[, ..columns]
    d
}
