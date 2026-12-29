# Rscript verification/contacts/check_66e2.R
# Compare every region by context and every tile in both numerical
# arrays. Original sums are float64 of float32 fractions in position
# order, so require exact appearance of every cell before use.
source("verification/contacts/compare.R")
source("66_noncg/pilot_windows.R")
old <- "/data2/codex/work/retained/noncg/regions"
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste0("chr",1:19,collapse = ",")), ",", fixed = TRUE)[[1L]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX", "")
h5 <- reticulate::import("h5py", convert = FALSE)
rows <- list()
for (ch in targets) {
    a <- h5$File(region_file(ch), "r")
    b <- h5$File(file.path(old,paste0(ch,".h5")), "r")
    for (field in c("row","tiles")) stopifnot(all(read_region_matrix(a,field) == read_region_matrix(b,field)))
    for (field in c("labels","track_names","zones")) {
        first <- unlist(reticulate::py_to_r(a$attrs[[field]]))
        second <- unlist(reticulate::py_to_r(b$attrs[[field]]))
        stopifnot(identical(as.character(first), as.character(second)))
    }
    for (id in pilot_tracks) for (stat in c("n","m")) for (zone in c(all_zones,"tiles")) {
        key <- paste(id,stat,zone,sep = "/")
        x <- read_region_matrix(a,key)
        y <- read_region_matrix(b,key)
        stopifnot(identical(dim(x),dim(y)), !anyNA(x), !anyNA(y))
        diff <- which(x != y)
        i <- if (length(diff)) arrayInd(which.max(abs(x-y)), dim(x)) else c(NA_integer_,NA_integer_)
        rows[[paste(ch,key)]] <- data.table(chr = ch, track = id, stat = stat, zone = zone,
            n = length(x), different = length(diff), max_abs = max(abs(x-y)), row = i[1], context = context_names[i[2]])
    }
    a$close()
    b$close()
    cat(ch, "all 160 arrays checked\n")
}
checks <- rbindlist(rows)
print(checks[, .(n = sum(as.numeric(n)), different = sum(different), maximum = max(max_abs)), by = stat])
write_precise(checks, paste0("verification/contacts/66e2_arrays", tag,".tsv"))
if (any(checks$different > 0L)) { print(checks[different > 0L][1]); stop("Pilot window disagreement") }
