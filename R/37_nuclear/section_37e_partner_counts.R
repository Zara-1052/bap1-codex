# 37_nuclear/section_37e_partner_counts.R
# How many contacts reach each external target on a different chromosome?
# Unit  a source bin in a lab library or public aggregate
# Inputs  37d2 grids and Cooler files with genome-wide ICE or KR normalization
# Outputs  37_nuclear/tables/network/{study} per-bin and chromosome-block RDS,
#          plus {study}_depth.tsv. Requires EC2 storage and mariner R.
# Working directory  research/R. Rscript 37_nuclear/section_37e_partner_counts.R

suppressPackageStartupMessages({ library(data.table); library(Matrix) })
source("shared/precision.R")
source("37_nuclear/trans_counts.R")
source("37_nuclear/trans_expected.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
studies <- c("lab100", "public_unmasked", "public_extended", "public_common", "lab25")
requested <- Sys.getenv("HIC_NUCLEAR_STUDIES", "")
if (nzchar(requested)) studies <- strsplit(requested, ",", fixed = TRUE)[[1]]
# For an isolated sample or a restart, give exact comma-separated labels.
only <- strsplit(Sys.getenv("HIC_NUCLEAR_SAMPLES", ""), ",", fixed = TRUE)[[1L]]

# 37e.1  Inspect one sample and one enhancer-overlapping bin ----------------
# In lab maps the common mask includes both ages. The per-map public
# tests instead retain each file's own finite positive autosomal weights.
first_grid <- readRDS(file.path(out, paste0(studies[1], "_grid.rds")))
first_sample <- if (length(only)) only[1] else first_grid$sources$sample[1]
first_basis <- partner_basis(first_grid, first_sample)
example <- which(first_basis$good & first_basis$q[, "enh"] > 0)[1L]
print(first_grid$bins[example])
print(first_basis$q[example, ])
raw_pixels <- measure_contacts(first_grid, first_sample, first_basis)
first <- contact_tables(raw_pixels, first_grid, first_basis)
print(first$bins[sum(first_basis$good[1:example]), .(chrom, start, end, enh, raw_observed_enh,
                         raw_expected_enh, raw_conditional_enh, balanced_oe_enh)])

# 37e.2  Preserve both the sample table and the chromosome margins ---------
# Check these identities when linking a file back to a sample. All inputs
# are read from their own source maps, never from previous score tables.
save_library <- function(result, directory) {
    root <- file.path(directory, result$details$sample)
    bins_file <- paste0(root, ".rds")
    blocks_file <- paste0(root, "_blocks.rds")
    saveRDS(result$bins, bins_file)
    saveRDS(result$blocks, blocks_file)
    meta <- list(details = result$details, bins_sha = digest::digest(file = bins_file, algo = "sha256"),
                 blocks_sha = digest::digest(file = blocks_file, algo = "sha256"))
    jsonlite::write_json(meta, paste0(root, ".json"), pretty = TRUE, auto_unbox = TRUE, digits = NA)
    cat("Saved", bins_file, nrow(result$bins), "eligible bins\n")
}
for (study in studies) {
    grid <- readRDS(file.path(out, paste0(study, "_grid.rds")))
    directory <- file.path(out, "network", study)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    labels <- if (length(only)) only else grid$sources$sample
    stopifnot(all(labels %in% grid$sources$sample))
    depths <- list()
    for (id in labels) {
        if (study == studies[1] && id == first_sample) {
            result <- first
        } else {
            basis <- partner_basis(grid, id)
            counts <- measure_contacts(grid, id, basis)
            result <- contact_tables(counts, grid, basis)
        }
        print(as.data.table(result$details))
        save_library(result, directory)
        depths[[id]] <- as.data.table(result$details)
    }
    # For partial runs retain completed per-sample files. 37f reads the
    # manifest in full sample order and assembles the final depth table.
    if (!length(only)) write_precise(rbindlist(depths), file.path(out, paste0(study, "_depth.tsv")))
}
