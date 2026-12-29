# 36_architecture/section_36m2_partner_enrichment.R
# Which individual partner choices remain after matching distance and visibility?
# Unit  one eligible contact pair, then cross-products within a chromosome pair
# Inputs  36m1 edge order, 36a2 lab maps, 36b4 Dip-C pools and 36k1 Chd4 maps
# Outputs  36_architecture/tables/{gram_*.rds,edge_qc.tsv,edge_digests.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36m2_partner_enrichment.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/partner_fit.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "36_architecture/tables"
lab <- fread(file.path(out, "libraries.tsv"))$id
comparison <- fread(file.path(out, "chd4_samples_source.tsv"))$sample
labels <- c(external_maps, lab, comparison)
channels <- c("near","ultra","trans")
selected <- strsplit(Sys.getenv("ARCHITECTURE_CHANNELS", ""), ",", fixed = TRUE)[[1]]
if (!length(selected)) selected <- channels
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "1"))
stopifnot(all(selected %in% channels))

# 36m2.1  Work one map at a time, keeping all zero observations -----------
# The 36m1 fit restores margins and stratum totals independently in each
# map. The data product that entered the historical cross-products was
# stored at single precision. Save fingerprints in that same edge order.
fit_map <- function(row, edge) {
    counts <- contact_counts(row$sample, row$version)
    observed <- counts[edge$packed]
    fit <- fit_contacts(edge$i, edge$j, edge$group, observed, length(edge$chromosomes))
    score <- float32(fit$score)
    digest <- digest::digest(writeBin(score, raw(), size = 4L, endian = "little"), algo = "sha256", serialize = FALSE)
    diagnostic <- cbind(row, fit$diagnostic, sha256 = digest)
    cat(row$channel, row$version, row$sample, length(score), "pairs after", fit$diagnostic$iter, "updates\n")
    list(score = score, diagnostic = diagnostic)
}
for (channel in selected) {
    edge <- readRDS(file.path(out, paste0("edges_", channel, ".rds")))
    design <- rbind(data.table(channel, version = "external", sample = external_maps),
                    data.table(channel, version = "raw", sample = c(lab, comparison)),
                    data.table(channel, version = "balanced", sample = c(lab, comparison)))
    # The Chd4 study supplies raw counts in both comparisons. Only the
    # twelve Bap1 inputs change when lab balancing is requested.
    maps <- parallel::mclapply(seq_len(nrow(design)), function(i) fit_map(design[i], edge), mc.cores = workers)
    bad <- which(!vapply(maps, is.list, TRUE))
    if (length(bad)) { print(design[bad[1L]]); stop("Contact fit failed for ", maps[[bad[1L]]]) }
    checks <- rbindlist(lapply(maps, "[[", "diagnostic"))
    write_precise(checks, file.path(out, paste0("edge_qc_", channel, ".tsv")))

    # 36m2.2  Retain each block separately before any projection -----------
    # Each omission removes every edge incident on that chromosome.
    # Reconstruct one raw vector interactively with fit_map(design[1], edge).
    left <- edge$chromosomes[edge$i]
    right <- edge$chromosomes[edge$j]
    for (form in c("raw","balanced")) {
        rows <- which(design$version %in% c("external",form))
        stopifnot(identical(design$sample[rows], labels))
        values <- do.call(cbind, lapply(maps[rows], "[[", "score"))
        products <- chromosome_products(values, labels, left, right)
        stopifnot(sum(products$gram[, length(labels)+1L, length(labels)+1L]) == length(edge$i))
        file <- file.path(out, paste0("gram_", channel, "_", form, ".rds"))
        saveRDS(products, file)
        cat("Saved", length(products$keys), "blocks in", file, "\n")
    }
}
if (all(file.exists(file.path(out, paste0("edge_qc_", channels, ".tsv"))))) {
    summary <- rbindlist(lapply(channels, function(k) fread(file.path(out, paste0("edge_qc_", k, ".tsv")))))
    write_precise(summary[, !"sha256"], file.path(out, "edge_qc.tsv"))
    write_precise(summary[, .(channel, version, sample, n, sha256)], file.path(out, "edge_digests.tsv"))
}
