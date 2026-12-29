# Rscript verification/contacts/replay_66d_index.R
# The first process-pool launch stopped before an extraction. Its
# thread-pool successor obtained no WGBS sites at chr10. Directly measure
# the effect of restoring every chromosome with the historical decoder.
source("verification/contacts/compare.R")
source("66_noncg/pilot_sites.R")
library(Biostrings)
inventory <- readRDS("66_noncg/tables/pilot_header_counts.rds")
pybw <- reticulate::import("pyBigWig", convert = FALSE)
np <- reticulate::import("numpy", convert = FALSE)
# Same synthetic sequence test, using PCG64. All observed-site comparisons
# are separate and do not depend on it.
random <- np$random$default_rng(148L)
letters <- array_from_file(random$choice(as.list(c("A","C","G","T","N")), size = 15000L))
seq <- DNAString(paste0(letters, collapse = ""))
encoded <- context_at(padded_reference(seq), 0:14999)
obs <- direct_context(seq, 0:14999)
stopifnot(all(encoded == obs), setequal(unique(encoded), c(context_codes,16L)))
cat("Sequence orientation check for all", length(obs), "positions\n")
old <- "../investigations/noncg/logs"
stopifnot(any(grepl("Read-only file system", readLines(file.path(old,"pilot_extract.log")))))
# Run the failing lexical chromosome lookup on each affected input.
results <- list()
for (track in pilot_tracks[startsWith(pilot_tracks, "wgbs")]) {
    path <- inventory$tracks$path[match(track, inventory$tracks$track)]
    reader <- pybw$open(path)
    for (ch in paste0("chr",10:19)) {
        n <- inventory$sizes[[ch]]
        found <- 0
        for (left in seq.int(0L, n - 1L, by = 6000000L)) {
            values <- array_from_file(reader$values(ch, left, min(n, left + 6000000L), numpy = TRUE))
            found <- found + sum(is.finite(values))
        }
        logged <- inventory$logged[[track]][ch]
        results[[paste(ch,track)]] <- data.table(track, chr = ch, recovered_pyBigWig = found,
                         source_export = logged, missing = logged - found)
        cat(track, ch, found, "with old retrieval,", logged, "in the source log\n")
    }
    reader$close()
}
d <- rbindlist(results)
failed <- readLines(file.path(old, "pilot_extract_2.log"))
write_precise(d, "verification/contacts/66d_index.tsv")
# Each old chromosome worker stopped at the first empty track. The
# last completed WGBS sample differs by chromosome. Verify its count
# before the corresponding empty read, including the truncated chr11.
for (ch in paste0("chr",10:13)) {
    stopifnot(any(grepl(paste0("contexts ", ch, " {'n_obs': 0"), failed, fixed = TRUE)))
    done <- grep(paste0("^", ch, " wgbs_"), failed, value = TRUE)
    group <- d[chr == ch]
    stopifnot(which(group$recovered_pyBigWig == 0)[1] == length(done) + 1L)
    for (j in seq_along(done)) {
        expected <- paste0(ch, " ",group$track[j], " {'n_obs': ", group$recovered_pyBigWig[j], ",")
        stopifnot(startsWith(done[j], expected))
    }
}
print(d[, .(affected = sum(missing != 0), missing = sum(missing)), by = track])
