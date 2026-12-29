# Rscript verification/external/check_07h.R
# Run the historical replays in replay_07_versions.py first. All keys,
# counts and file identities use exact equality. 09d's printed peak
# summaries retain the original ten significant digit check.
source("verification/core/compare.R")
data.table::setDTthreads(2)
audit <- file.path("verification/external/iterations/07", Sys.getenv("BAP1_REPLAY_07", "audit1"))
initial <- "../reviews/final/initial"
tables <- "07_regional_counts/tables"
previous <- "07_regional_counts/historical/endpoint_attempts"
checks <- list()
sha <- function(path) digest::digest(file = path, algo = "sha256")
initial_files <- function(stem) {
    x <- read.table(file.path(initial, paste0(stem, ".sha256")), stringsAsFactors = FALSE)
    setNames(x$V1, basename(x$V2))
}
beds <- initial_files("bed")
counts <- initial_files("recovered_counts")
versions <- c("unique", "duplicate", "bed5", "bed4")
records <- list()
for (version in versions) {
    dir <- file.path(audit, version)
    if (version == "bed4" && dir.exists(file.path(audit, "bed4_complete")))
        dir <- file.path(audit, "bed4_complete")
    transcript <- readLines(file.path(dir, "console.log"))
    if (version == "unique") {
        stopifnot(tail(transcript, 1) == "AssertionError",
                  any(grepl("assert not t.duplicated(COLUMNS).any()", transcript, fixed = TRUE)),
                  !file.exists(file.path(dir, "P12_peaks.bed.gz")))
    }
    if (version == "duplicate") {
        stopifnot(tail(transcript, 1) == "KeyError: 'P12'",
                  any(grepl("conf.at[c,age]", transcript, fixed = TRUE)),
                  !file.exists(file.path(dir, "P12_peaks.tsv.gz")))
    }
    for (age in c("adult", "P12")) for (unit in c("genes", "peaks")) {
        label <- paste(age, unit, sep = "_")
        if (age == "P12" && version == "unique") next
        file <- paste0(label, ".bed.gz")
        bed <- data.table::fread(file.path(dir, file), header = FALSE, data.table = FALSE)
        actual <- if (unit == "genes" && version != "bed4") {
            old <- read_tsv(file.path(previous, paste0(age, "_historical_fields.tsv.gz")))
            stopifnot(!any(old$valid_bed_score))
            old[1:5]
        } else data.table::fread(file.path("07_regional_counts/bed", file), header = FALSE, data.table = FALSE)
        checks[[paste(version, label, "export")]] <- compare_tables(setNames(actual, names(bed)),
                bed, paste(version, label, "export"))
        if (age == "adult" && version != "bed4")
            stopifnot(sha(file.path(dir, file)) == beds[[file]])
        if (age == "P12" && version == "duplicate") next
        file <- paste0(label, ".tsv.gz")
        records[[paste(version, label)]] <- data.frame(version, label,
               original = counts[[file]], regenerated = sha(file.path(dir, file)))
        checks[[paste(version, label, "counts")]] <- compare_tables(
            readRDS(file.path(tables, paste0(label, ".rds"))), file.path(dir, file),
            paste(version, label, "counts"))
    }
    if (version != "unique") {
        # DiffBind values were serialized to thirteen significant figures.
        checks[[paste(version, "summits")]] <- compare_tables(file.path(tables, "P12_duplicated_summit.tsv"),
            file.path(dir, "P12_duplicated_summit.tsv"), paste(version, "summits"),
            c("Peak_Chr","Peak_Start","Peak_End"), c("Fold","FDR","Conc","Conc_mut","Conc_ctrl","p.value"),
            rtol = 6e-13, atol = 1e-16)
    }
    if (version %in% c("bed5", "bed4"))
        checks[[paste(version, "flow")]] <- compare_tables(file.path(tables, "flow.tsv"),
            file.path(dir, "flow.tsv"), paste(version, "flow"), c("stage","unit","category","archived"))
}
records <- do.call(rbind, records)
data.table::fwrite(records, "verification/external/07h_hashes.tsv", sep = "\t")
stopifnot(all(records$original == records$regenerated))

# The December 18 plotting code predates the endpoint correction. Link its
# data to the original-coordinate panels only. All margin categories matter.
fig <- file.path(audit, "results/results")
old <- "09_endpoint_effects/historical"
checks$peaks <- compare_tables(file.path(old, "plot_peaks.tsv"), file.path(fig, "plot_peaks.tsv"),
    "early peaks", c("group", "mark"), c("median","mean","q10","q90","F1","F2","M1","M2"), 1e-10, 6e-10)
checks$bins <- compare_tables(file.path(old, "plot_gene_counts.tsv"), file.path(fig, "plot_gene_counts.tsv"),
    "early histogram")
summaries <- read_tsv("../investigations/counts/results/equivalence.tsv")
z <- subset(summaries, unit == "genes" & design == "sex_batch" & subset == "opposing_calls")
z$equivalent <- z$inside
z$version <- "archived"
test <- read_tsv(file.path(old, "plot_margin_tests.tsv"))
checks$margins <- compare_tables(test, z[names(test)], "early equivalence", "margin")
for (plot in c("peak_changes.png", "equivalence.png"))
    stopifnot(sha(file.path(audit, "results/figures", plot)) == sha(file.path("../investigations/counts/figures", plot)))
# The prepare_ub entry point had an earlier import-order failure. Recheck
# the identity and the failed operation, without invoking a staging run.
setup <- "verification/external/iterations/59"
stopifnot(sha(file.path(setup, "prepare_initial.txt")) == sha(file.path(initial, "prepare_ub.py.txt")))
failure <- readLines(file.path(setup, "prepare_initial.log"))
stopifnot(any(grepl("cannot import name 'GROUPS'", failure, fixed = TRUE)),
          any(grepl("fragments/contrasts.py", failure, fixed = TRUE)))
save_comparison(do.call(rbind, checks), "verification/external/07h.tsv")
