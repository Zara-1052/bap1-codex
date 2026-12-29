# 66_noncg/section_66d3_site_support.R
# Do the regenerated autosomal observations account for the whole-track totals?
# Unit  chromosome by chemistry and mouse
# Inputs  66d1 headers, 66d2 chromosome QC and original EM-seq BigWigs
# Outputs  66_noncg/tables/{pilot_extract_qc.tsv,pilot_whole_counts.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66d3_site_support.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/pilot_sites.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
directory <- "66_noncg/sites"
inventory <- readRDS(file.path(out, "pilot_header_counts.rds"))
autosomes <- paste0("chr", 1:19)
additional <- c("chrX","chrY","chrM")
chunk <- 6000000L
pybw <- reticulate::import("pyBigWig", convert = FALSE)

# 66d3.1  Every autosomal track must have actual data and completed probes
# Record the dimensions and source version before adding any chromosome.
by_chromosome <- list()
for (ch in autosomes) for (id in pilot_tracks) {
    stem <- file.path(directory, ch, id)
    counts <- fread(paste0(stem, "_counts.tsv"))
    probes <- fread(paste0(stem, "_probes.tsv"))
    stopifnot(nrow(counts) == 1L, counts$track == id, counts$chr == ch,
         counts$validated == nrow(probes), all(probes$observed == probes$checked),
         counts$n_obs > 0L, counts$n_invalid <= .001 * counts$n_obs)
    row <- inventory$tracks[track == id]
    counts[, `:=`(source_size = row$size, source_mtime = row$mtime_ns)]
    by_chromosome[[paste(ch,id)]] <- counts
}
summary <- rbindlist(by_chromosome)
print(summary[, .(observed = sum(n_obs), other = sum(n_invalid), positive = sum(positive),
                  fraction_sum = sum(sum_fraction), probes = sum(validated)), by = track])
write_precise(summary, file.path(out, "pilot_extract_qc.tsv"))

# 66d3.2  The downstream tests use autosomes only. The BigWig header
# includes sex chromosomes and mitochondria. Add their counts as a check
# using the WGBS log or explicit EM base coverage.
counts <- list()
for (id in pilot_tracks) {
    row <- inventory$tracks[track == id]
    autosomal <- summary[track == id, sum(n_obs)]
    if (startsWith(id, "wgbs")) {
        extra <- inventory$logged[[id]][additional]
    } else {
        reader <- pybw$open(row$path)
        extra <- vapply(additional, function(ch) {
            n <- reticulate::py_to_r(reader$chroms(ch))
            sum(vapply(seq.int(0L, n - 1L, by = chunk), function(a) {
                values <- array_from_file(reader$values(ch, a, min(a + chunk, n), numpy = TRUE))
                sum(is.finite(values))
            }, 0))
        }, 0)
        reader$close()
    }
    observed <- autosomal + sum(extra)
    if (observed != row$n_sites_all_chroms) stop("Whole-file discrepancy in ", id)
    counts[[id]] <- data.table(track = id, autosomal = autosomal, chrX = extra[1], chrY = extra[2],
                             chrM = extra[3], combined = observed, header = row$n_sites_all_chroms)
}
print(rbindlist(counts))
write_precise(rbindlist(counts), file.path(out, "pilot_whole_counts.tsv"))
cat("Saved verified whole-file counts and eight independent autosomal series in", out, "\n")
