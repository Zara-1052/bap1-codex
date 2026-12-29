# Rscript verification/external/check_02lm0104.R
# Every library, location and digest is exact. The coverage-weighted
# BigWig mean may differ by the last digits of a binary double. Both
# values are calculated over the entire 1 Mb using stored float32 runs.
source("verification/core/compare.R")
tables <- "02_lab_materials/tables"
fresh <- file.path("verification/external/iterations/02lm",
                   Sys.getenv("BAP1_REPLAY_MATERIALS","check1"), "manifests")
archive <- "../manifests"
q <- function(name) read_tsv(file.path(tables, name))
check <- list()
files <- q("workbooks.tsv")
source_log <- readLines("../logs/grant_file_check.log")
stopifnot(all(paste(files$id, files$sha256) %in% source_log))
for (ref in c(archive, fresh)) {
    check[[paste(ref,"RNA")]] <- compare_tables(q("emx_labels.tsv"), file.path(ref, "emx_labels.tsv"),
                                                paste(ref, "Emx1"), "sample")
    ub <- read_tsv(file.path(ref, "early_ub_identity.tsv"))
    check[[paste(ref,"BAM")]] <- compare_tables(q("early_ub_identity.tsv")[names(ub)], ub,
                                                paste(ref, "early ub"), "path")
    check[[paste(ref,"pilot")]] <- compare_tables(q("pilot_tracks.tsv"), file.path(ref, "pilot_tracks.tsv"),
            paste(ref, "covered bases"), "path", numeric_fields = "chr1_10_11Mb", atol = 5e-15)
}
pilot <- q("pilot_coverage.tsv")
stopifnot(nrow(pilot) == 17, all(pilot$bases == 1000000), all(pilot$uncovered == 0))
# Missing FASTQs are not assigned archived byte counts.
lanes <- q("lane_pairs.tsv")
reported <- read_tsv(file.path(archive,"prc1_batch.tsv"))
fields <- setdiff(names(reported), "bytes")
check$expected <- compare_tables(lanes[fields], reported[fields], "expected lane and mate keys", "filename")
size <- merge(lanes[c("label", "filename", "bytes", "nonempty", "supplied_sam")],
              reported[c("filename", "bytes")], by = "filename", suffixes = c("_now", "_recorded"))
stopifnot(nrow(size) == 48, all(size$bytes_recorded > 0),
          all(is.na(size$bytes_now) | size$bytes_now == size$bytes_recorded))
data.table::fwrite(size, "verification/external/02lm03_files.tsv", sep = "\t", na = "NA")
print(with(size, table(nonempty, supplied_sam)))
# Check that the repeat name search independently agrees about the
# changed scope, including the two additional names in repos/new.
today <- q("grant_search.tsv")
check$scope <- compare_tables(today, file.path(fresh, "grant_search.tsv"), "current name search","directory")
old <- read_tsv(file.path(archive, "grant_search.tsv"))
change <- merge(old, today, by = "directory", all = TRUE, suffixes = c("_recorded", "_now"))
print(change[is.na(change$files_now) | change$files_now != change$files_recorded, ])
data.table::fwrite(change,"verification/external/02lm04_scope.tsv",sep = "\t",na = "NA")
keys <- c("Emx1","Dnmt3a","human")
stopifnot(all(colSums(today[keys]) == colSums(old[keys])))
save_comparison(do.call(rbind, check), "verification/external/02lm0104.tsv")
