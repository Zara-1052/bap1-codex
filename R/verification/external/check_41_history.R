# Rscript verification/external/check_41_history.R
# From the externally defined sites to all 726,730 windows. The original
# parquet sources were retired after the first check. Use independently
# rebuilt archives in this replay. Preserve the same decimal precision.
source("verification/external/measurements.R")
study <- "41_development"
tables <- file.path(study,"tables")
history <- file.path("verification/external/iterations/41", Sys.getenv("BAP1_REPLAY_41", "history1"))
results <- file.path(history, "investigations/development/results")
retained <- file.path(history, "retained/development")
data.table::setDTthreads(2L)
mm9 <- readRDS(file.path(tables, "frank_mm9.rds"))
fields <- grep("_r[123]$", names(mm9), value = TRUE)
mm9[fields] <- lapply(mm9[fields], function(x) as.numeric(sprintf("%.9g", x)))
ev <- list(compare_tables(mm9, file.path(results, "frank_mm9.tsv.gz"), "clusters",
                          numeric_fields = fields, rtol = 2e-15),
    compare_tables(readRDS(file.path(tables, "mm10_frank.rds")),
                   file.path(results, "mm10_frank.tsv.gz"), "mm10_frank"))
for (panel in c("frank","zic")) {
    input <- readRDS(file.path(tables, panel, "anchors.rds"))
    numeric <- if (panel == "frank") fields else c("zic_p7","zic_p60","zic_log_change","zic_log_mean")
    tsv <- if (panel == "frank") "frank_sites.tsv.gz" else "zic_anchors.tsv.gz"
    for (path in c(file.path(results, tsv), file.path(retained, panel, "anchors.parquet"))) {
        external <- if (endsWith(path, ".gz")) read_tsv(path) else read_parquet(path)
        ev[[path]] <- compare_tables(input, external, paste(panel, basename(path)),
                           numeric_fields = numeric, rtol = 4e-15, atol = if (panel == "frank") 0 else 1e-15)
    }
}
stops <- c(zic_anchors = "ValueError: Late , NA", frank_lift = "seqlevels in incompatible orders",
           frank_reciprocal = "type 'S4' passed to shift()")
for (i in names(stops)) {
    for (loc in c(history, "../logs")) {
        lines <- readLines(file.path(loc, paste0(i, ".log")))
        stopifnot(any(grepl(stops[i], lines, fixed = TRUE)))
    }
}
zic <- read_tsv(file.path(results, "zic_anchors.tsv.gz"))
reject <- which(grepl("(^|,)[ ]*NA[ ]*(,|$)", zic$dhs_labels))
stopifnot(!any(grepl("(^|,)[ ]*NA[ ]*(,|$)", zic$ac_labels)))
bad <- data.frame(zic[reject, c("zic_key", "zic_class")], assay = "DNase",
                  label = zic$dhs_labels[reject], accepted = FALSE, later_class = zic$dhs_class[reject])
ev$rejected <- compare_tables(file.path(study, "historical/rejected_labels.tsv"), bad, "historical labels")
mapped <- read_tsv(file.path(study, "historical/mapped_sites.tsv"))
line <- grep("^1: ", readLines(file.path(history, "frank_map.log")), value = TRUE)
stopifnot(length(line) == 1, identical(mapped$kept, scan(text = sub("1: ", "", line, fixed = TRUE),
                                                       what = 1L, quiet = TRUE)))
save_comparison(do.call(rbind,ev), "verification/external/41m_sites.tsv")
windows <- c("core","near","local","regional")
checks <- rbind(compare_windows(file.path(tables,"frank"), file.path(retained,"frank"), "frank", windows),
                compare_windows(file.path(tables,"zic"), file.path(retained,"zic"), "zic", c("full", windows)))
save_comparison(checks, "verification/external/41m_measurements.tsv")
stopifnot(identical(read_tsv("verification/external/41m_measurements.tsv"),
                    read_tsv("verification/external/41f.tsv")))
