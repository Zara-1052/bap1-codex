# 66_noncg/pilot_measurements.R
# Common context definitions and exact row mapping for the pilot assays.
source("66_noncg/pilot_windows.R")
pilot_methods <- c("emseq","wgbs")
subsets <- list(CAC = "CAC", CAother = c("CAA","CAG","CAT"),
                CA = c("CAA","CAC","CAG","CAT"), CC = c("CCA","CCC","CCG","CCT"),
                CT = c("CTA","CTC","CTG","CTT"), CY = grep("^C[CT]", context_names, value = TRUE),
                CH = context_names)
subsets <- c(subsets, setNames(as.list(setdiff(context_names, "CAC")), setdiff(context_names, "CAC")))

# Aggregate across specified triplets before dividing. 'm' is the sum
# of site fractions, never the number of reads. A site with no coverage
# in a library cannot contribute to a rate for that library.
sum_context <- function(x, name) {
    fields <- match(subsets[[name]], context_names)
    stopifnot(length(fields) > 0L, !anyNA(fields), length(dim(x)) == 3L)
    total <- matrix(x[, , fields[1]], nrow = dim(x)[1], ncol = dim(x)[2],
                    dimnames = dimnames(x)[1:2])
    for (i in fields[-1L]) total <- total + x[, , i]
    total
}
protected_percent <- function(n, m) 100 * m / ifelse(n > 0L, n, NA_real_)
pilot_effect <- function(x) {
    stopifnot(ncol(x) == length(pilot_tracks))
    cbind(emseq = ((x[, 3] + x[, 4]) - (x[, 1] + x[, 2])) / 2,
          wgbs = ((x[, 7] + x[, 8]) - (x[, 5] + x[, 6])) / 2)
}
# Read a specific zone from every chromosome, retaining original
# zero-based region indices as coordinates and converting for R lookups.
pilot_zone <- function(regions, zone) {
    stopifnot(all(regions$row == seq_len(nrow(regions)) - 1L), zone %in% all_zones)
    dims <- c(nrow(regions), length(pilot_tracks), length(context_names))
    axes <- list(NULL, pilot_tracks, context_names)
    n <- array(0L, dims, dimnames = axes)
    m <- array(0, dims, dimnames = axes)
    filled <- logical(nrow(regions))
    h5 <- reticulate::import("h5py", convert = FALSE)
    for (ch in paste0("chr",1:19)) {
        f <- h5$File(region_file(ch), "r")
        rows <- read_region_matrix(f, "row") + 1L
        stopifnot(!any(filled[rows]), all(regions$chr[rows] == ch),
                  all(unlist(reticulate::py_to_r(f$attrs[["labels"]])) == context_names))
        for (id in pilot_tracks) {
            n[rows, id, ] <- read_region_matrix(f, paste(id,"n",zone,sep = "/"))
            m[rows, id, ] <- read_region_matrix(f, paste(id,"m",zone,sep = "/"))
        }
        f$close()
        filled[rows] <- TRUE
    }
    stopifnot(all(filled), min(n) >= 0L, min(m) >= -1e-7, max(m - n) <= 1e-7)
    list(n = n, m = m)
}
# Restrict the core to an arbitrary sequence of zero-based row IDs.
read_pilot_core <- function(rows = NULL, file = "66_noncg/tables/pilot_core.h5") {
    h5 <- reticulate::import("h5py", convert = FALSE)
    f <- h5$File(file, "r")
    on.exit(f$close())
    stopifnot(all(unlist(reticulate::py_to_r(f$attrs[["labels"]])) == context_names),
              all(unlist(reticulate::py_to_r(f$attrs[["track_names"]])) == pilot_tracks))
    row_id <- read_region_matrix(f, "row")
    if (is.null(rows)) rows <- row_id
    stopifnot(all(row_id[rows + 1L] == rows), length(rows) > 0L, all(rows >= 0))
    bounds <- range(rows)
    slice <- reticulate::import_builtins(convert = FALSE)$slice(as.integer(bounds[1]), as.integer(bounds[2] + 1))
    values <- lapply(c("n","m"), function(field) {
        mat <- array_from_file(f[[field]]$`__getitem__`(slice))
        mat <- mat[rows - bounds[1] + 1L, , , drop = FALSE]
        dimnames(mat) <- list(NULL, pilot_tracks, context_names)
        mat
    })
    setNames(values, c("n","m"))
}
