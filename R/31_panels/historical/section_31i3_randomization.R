# 31_panels/historical/section_31i3_randomization.R
# Which effects came from scattering intervals over chromosome prefixes?
# Unit  one randomized set of original widths, with the same draw across targets
# Inputs  November 1 BEDs and 31b mask. Outputs  historical/spatial_draws/ and spatial_tests.tsv
# Working directory  research/R. Rscript 31_panels/historical/section_31i3_randomization.R
#
# Historical error. This deliberately samples invalid positions. For legal
# placements see 31i. Each run of this script is a new reconstruction.
source("31_panels/spatial.R")
source("31_panels/historical/prefix_sampler.R")
root <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "workdir/overlap/runs")
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
output <- "31_panels/historical"
dir.create(file.path(output, "spatial_draws"), recursive = TRUE, showWarnings = FALSE)
draws <- 10000L
seed <- 42L
# See verification/contacts/identify_prefix_streams.R for the independent
# stream splits inferred from a single archived full-peak cell per design.
streams <- c(loops = 12L, crosswise = 16L, K27ac = 8L, K27me3 = 8L)
modes <- c("fullpeak", "summit")

# 31i.5  Summarize 10,000 interval-overlap draws, retaining their order -------
# Count a query only once for each target, then double the smaller inclusive
# tail. The former odds ratios instead refer to covered base pairs (31i).
summarize_draws <- function(simulated, query, targets) {
    observed <- vapply(targets, function(y) sum(hits(query, y)), integer(1))
    mu <- colMeans(simulated)
    sdv <- apply(simulated, 2, sd)
    z <- ifelse(sdv > 0, (observed - mu) / sdv, 0)
    smaller <- pmin(colSums(sweep(simulated, 2, observed, ">=")),
                    colSums(sweep(simulated, 2, observed, "<=")))
    p <- pmin(1, (2 * smaller + 1) / (nrow(simulated) + 1))
    data.table(target = names(targets), n = nrow(query), observed,
               null_mean = mu, null_sd = sdv, z, p_perm = p,
               log2OE_perm = ifelse(observed == 0, -10,
                   ifelse(mu > 0, pmin(10, pmax(-10, log2(observed / mu))), NA_real_)))
}

# 31i.6  Reconstruct loop, cross-mark and cross-age randomizations ------------
# The same named resolution can have a different footprint. Keep these
# hypothesis families separate, including the original diagonal entries.
# By default every set is regenerated. A restart can explicitly supply the
# first complete sets from this very run, after verifying their checksums.
completed <- as.integer(Sys.getenv("HIC_COMPLETED_PREFIX_SETS", "0"))
completed_streams <- as.integer(Sys.getenv("HIC_COMPLETED_PREFIX_STREAMS", "0"))
stream_folder <- file.path(output, "spatial_draws", "streams")
dir.create(stream_folder, showWarnings = FALSE)
index <- 0L
all_runs <- list()
for (mode in modes) for (study in names(streams)) {
    sets <- spatial_inputs(study, mode, root, mask)
    tests <- list()
    for (name in names(sets$queries)) {
        query <- sets$queries[[name]]
        widths <- query$end - query$start
        cat(study, mode, name, length(widths), "query intervals\n")
        filename <- paste(study, mode, name, sep = "_")
        path <- file.path(output, "spatial_draws", paste0(filename, ".rds"))
        index <- index + 1L
        if (index <= completed) {
            cat("Reading previously completed set from this run:", path, "\n")
            simulated <- readRDS(path)
            stopifnot(nrow(simulated) == draws, identical(colnames(simulated), names(sets$targets)))
        } else {
            simulated <- prefix_simulations(widths, sets$spaces[[name]], sets$targets,
                                             streams[[study]], draws, seed,
                                             checkpoint = file.path(stream_folder, filename),
                                             completed = if (index == completed + 1L) completed_streams else 0L)
            saveRDS(simulated, path)
        }
        results <- summarize_draws(simulated, query, sets$targets)
        tests[[name]] <- cbind(data.table(study, mode, query = name), results)
        print(results[1])
    }
    table <- rbindlist(tests)
    table[, padj := p.adjust(p_perm, "BH")]
    all_runs[[paste(study, mode)]] <- table
    fwrite(table, file.path(output, "spatial_draws", paste0(study, "_", mode, ".tsv")), sep = "\t")
}
results <- rbindlist(all_runs)
print(results[, .(cells = .N, significant = sum(padj < .05)), by = .(study, mode)])
fwrite(results, file.path(output, "spatial_tests.tsv"), sep = "\t", na = "NA")
cat("Saved legacy null draws and family-adjusted tests in", output, "\n")
