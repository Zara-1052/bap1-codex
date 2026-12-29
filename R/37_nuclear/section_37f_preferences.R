# 37_nuclear/section_37f_preferences.R
# Does enhancer enrichment reflect partner preference or trans contact abundance?
# Unit  one directed panel pair, library and optional chromosome omission
# Inputs  37e per-library chromosome matrices and masks
# Outputs  37_nuclear/tables/{study}_{enrichment,contrasts}.tsv.gz, {study}_depth.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37f_preferences.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("37_nuclear/partner_contrasts.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
studies <- c("lab100", "public_unmasked", "public_extended", "public_common", "lab25")
requested <- Sys.getenv("HIC_NUCLEAR_STUDIES", "")
if (nzchar(requested)) studies <- strsplit(requested, ",", fixed = TRUE)[[1]]

# 37f.1  Follow the two denominators in one library ------------------------
# Read the stored matrix from a specific library. A source chromosome on
# the first axis and a partner on the second identify an ordered pair.
first_grid <- readRDS(file.path(out, paste0(studies[1], "_grid.rds")))
example_id <- if ("adult_ctrl_M1" %in% first_grid$sources$sample) "adult_ctrl_M1" else first_grid$sources$sample[1]
example <- readRDS(file.path(out, "network", studies[1], paste0(example_id, "_blocks.rds")))
enhancer <- pair_estimates(example, "raw", "enh", "enh")
print(enhancer[omit == "none", .(obs, unif_exp, cond_exp, uniform, preference, supply)])
# Here the observed numerator is unchanged. Multiplication recovers
# enrichment from preference and supply, each measured in the same sample.
print(enhancer[omit == "none", .(uniform, product = preference * supply)])

# 37f.2  Retain every score and its leave-one-chromosome sensitivity --------
pairs <- contact_pairs(setdiff(example$names, "all"))
contrast_matrix <- direct_contrasts(pairs)
print(contrast_matrix["etv1_tx_loss_vs_brd4_tx_loss_to_enh", c("etv1_tx_loss_to_enh", "brd4_tx_loss_to_enh")])
write_precise(data.table(contrast = rownames(contrast_matrix), as.data.table(contrast_matrix)),
              file.path(out, "contact_contrast_weights.tsv"))
for (study in studies) {
    grid <- readRDS(file.path(out, paste0(study, "_grid.rds")))
    depths <- list()
    by_sample <- list()
    for (id in grid$sources$sample) {
        stem <- file.path(out, "network", study, id)
        meta <- jsonlite::fromJSON(paste0(stem, ".json"))
        file <- paste0(stem, "_blocks.rds")
        stopifnot(meta$blocks_sha == digest::digest(file = file, algo = "sha256"),
                  meta$details$sample == id, meta$details$bin_size == grid$resolution)
        depths[[id]] <- as.data.table(meta$details)
        blocks <- readRDS(file)
        stopifnot(identical(blocks$names, example$names), identical(blocks$chrom, example$chrom))
        by_sample[[id]] <- rbindlist(lapply(c("raw", "balanced"), function(label) {
            ratios <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
                pair_estimates(blocks, label, pairs$source[i], pairs$target[i])
            }))
            cbind(data.table(study = study, sample = id, scale = label), ratios)
        }))
    }
    enrichment <- rbindlist(by_sample)
    print(enrichment[scale == "balanced" & source == "enh" & target == "enh" & omit == "none",
                     .(sample, preference, supply, uniform)])
    scores <- contrast_scores(enrichment, contrast_matrix)
    write_precise(rbindlist(depths), file.path(out, paste0(study, "_depth.tsv")))
    write_precise(enrichment, file.path(out, paste0(study, "_enrichment.tsv.gz")))
    write_precise(scores, file.path(out, paste0(study, "_contrasts.tsv.gz")))
    cat(study, nrow(scores), "log2 sample contrasts\n")
}
cat("Saved observed and expected counts and log2 contrasts in", out, "\n")
