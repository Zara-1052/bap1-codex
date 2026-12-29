# Rscript verification/contacts/check_66d2.R
# Bitwise comparison of every observed position, oriented context and
# fraction. Test in blocks to avoid holding both chromosomes in memory.
source("verification/contacts/compare.R")
source("66_noncg/pilot_sites.R")
source("32_promoters/cooler.R")
site <- "66_noncg/sites"
old <- "/data2/codex/work/retained/noncg/pilot"
chs <- strsplit(Sys.getenv("NONCG_CHROMS", paste0("chr", 1:19, collapse = ",")), ",", fixed = TRUE)[[1]]
tracks <- strsplit(Sys.getenv("NONCG_PILOT_TRACKS", paste(pilot_tracks, collapse = ",")), ",", fixed = TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX", "")
test <- list()
for (ch in chs) {
    prior <- open_cooler(file.path(old, paste0(ch,".h5")))
    labels <- as.vector(reticulate::py_to_r(prior$attrs[["contexts"]]))
    stopifnot(all(unlist(labels) == context_labels), reticulate::py_to_r(prior$attrs[["chromosome"]]) == ch)
    for (track in tracks) {
        path <- file.path(site, ch, paste0(track, ".h5"))
        f <- open_cooler(path)
        n <- fread(file.path(site, ch, paste0(track, "_counts.tsv")))$n_obs
        for (field in c("p","c","v")) {
            x <- f[[field]]
            y <- prior[[paste0(track,"/",field)]]
            stopifnot(reticulate::py_to_r(x$shape)[[1]] == n, reticulate::py_to_r(y$shape)[[1]] == n)
            different <- 0
            first <- NA_real_
            maximum <- 0
            for (left in seq.int(0L, n - 1L, by = 2500000L)) {
                right <- min(n, left + 2500000L)
                a <- cooler_values(x, left, right)
                b <- cooler_values(y, left, right)
                if (is.raw(a)) a <- as.integer(a)
                if (is.raw(b)) b <- as.integer(b)
                stopifnot(length(a) == length(b), !anyNA(a), !anyNA(b))
                failures <- which(a != b)
                if (!length(failures)) next
                if (is.na(first)) first <- left + failures[1]
                different <- different + length(failures)
                maximum <- max(maximum, abs(a - b))
            }
            test[[paste(ch,track,field)]] <- data.table(chr = ch, track, field, n, different, maximum, first)
        }
        f$close()
        cat(ch, track, n, "all fields inspected\n")
    }
    prior$close()
}
checked <- rbindlist(test)
print(checked[, .(records = sum(as.numeric(n)), different = sum(different), maximum = max(maximum)), by = field])
write_precise(checked, file.path("verification/contacts", paste0("66d2_sites", tag, ".tsv")))
if (any(checked$different > 0L)) { print(checked[different > 0][1]); stop("Site discrepancy") }
