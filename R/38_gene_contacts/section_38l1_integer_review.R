# 38_gene_contacts/section_38l1_integer_review.R
# Does reassigning raw counts recover the same within-gene comparisons?
# Unit  individual CpG weight, then a gene by arm and library
# Inputs  01 counts, pool links and site availability, 03 annotation,
#         07 corrected BED and regional counts, 38a expanded mask
# Outputs  tables/direct_regions.rds, count_check.tsv, support.tsv, direct_arms/
# Working directory  research/R. Rscript 38_gene_contacts/section_38l1_integer_review.R

source("38_gene_contacts/integer_arms.R")
out <- gene_table_dir
folder <- file.path(out, "direct_arms")
dir.create(folder, showWarnings = FALSE)
pools <- fread(file.path(out, "libraries.tsv"))
donors <- fread("01_measurements/tables/deep_EM_evoC.tsv")
annotation <- fread("03_regions/tables/genes.tsv.gz")
ub <- fread("03_regions/tables/ub.tsv.gz")
atac <- fread("03_regions/tables/atac.tsv.gz")
masks <- fread(file.path(out, "mask.tsv.gz"))
first <- as.integer(Sys.getenv("DIRECT_FIRST_CHR", "1"))
stopifnot(first %in% 1:19)

# 38l.1  Verify independent donors and interval identities -------------------
# The 24 adult donors occur in pools of three. A held-out adult batch
# shares no donors with the batch used to assign baseline strata.
adult <- donors[, .(mice = .N), by = .(condition, sex, batch, sample, em_sample)][order(condition, sex, batch)]
stopifnot(!anyDuplicated(donors$tag), all(adult$mice == 3L), !anyDuplicated(adult$em_sample),
          identical(adult$sample, pools[stage == "adult", sample_id]),
          all(adult$batch == pools[stage == "adult", batch]))
print(adult)
stopifnot(all(annotation$gene_type == "protein_coding"),
          all(annotation$tss == ifelse(annotation$strand == "+", annotation$start, annotation$end - 1L)))
spans <- as_bed_ranges(annotation)
isolated <- GenomicRanges::countOverlaps(spans, spans) == 1L
stopifnot(all(isolated == !annotation$overlapping_gene))
reviewed <- list()
for (kind in c("genes", "peaks")) {
    regions <- as.data.table(readRDS(file.path("07_regional_counts/tables", paste0("adult_", kind, ".rds"))))
    regions[, c("start", "end") := .(zero_based_start, exclusive_end)]
    keys <- c("chrom", "start", "end", if (kind == "genes") "gene_id" else "Annotation")
    bed <- fread(file.path("07_regional_counts/bed", paste0("adult_", kind, ".bed.gz")),
                 header = FALSE, col.names = keys)
    idx <- bed[regions, on = keys, which = TRUE]
    stopifnot(length(idx) == nrow(bed), !anyNA(idx), !anyDuplicated(idx))
    regions[, clear := !overlaps_bed(regions, masks[chrom %in% autosomes])]
    regions[, keep := clear & eligible]
    if (kind == "genes") {
        j <- annotation[regions, on = keys, which = TRUE]
        stopifnot(!anyNA(j), !anyDuplicated(j))
        regions[, keep := keep & isolated[j]]
        regions[, c("tss", "strand") := .(annotation$tss[j], annotation$strand[j])]
    }
    reviewed[[kind]] <- regions
}
saveRDS(reviewed, file.path(out, "reviewed_spans.rds"))

# 38l.2  Recover sites directly and assign weights without arm means ---------
# The broad all_gains alternative includes marked intervals excluded by
# the DNA screen. Other tests require an eligible full peak in a clean span.
for (ch in autosomes[first:19]) {
    genes <- reviewed$genes[chrom == ch]
    peaks <- reviewed$peaks[chrom == ch]
    obs <- review_sites(ch, genes, peaks, ub[chrom == ch], atac[chrom == ch], pools)
    x <- obs$meta
    use <- list(all = rep(TRUE, nrow(x)), body = x$body, high_cov = x$covered,
                versus_below = x$gain | x$invariant, all_gains = rep(TRUE, nrow(x)),
                outside_ATAC = !x$active, ATAC = x$active)
    estimates <- list()
    for (key in names(use)) {
        gain <- if (key == "all_gains") x$all_gain else x$gain
        assignment <- direct_weights(x, gain, use[[key]])
        estimates[[key]] <- direct_arm_means(obs, assignment, genes, key, "all")
    }
    # Control matching is trained using two adult pools in one batch.
    # The stored test fold is the other batch. P12 values reuse the
    # selection information in THearly and are descriptive only.
    for (batch in 1:2) {
        codes <- match_controls(obs$values, batch)
        fold <- as.character(3L - batch)
        for (key in names(codes)) {
            assignment <- direct_weights(x, x$gain, use$all, codes[[key]])
            estimates[[paste(key, fold)]] <- direct_arm_means(obs, assignment, genes, key, fold)
        }
    }
    print(obs$qc)
    example <- assignment[gene %in% genes[name == "Kirrel3", row_id]]
    if (nrow(example)) print(head(example[weight > 0]))
    saveRDS(list(rows = rbindlist(estimates, fill = TRUE, use.names = TRUE),
                 support = obs$support, qc = obs$qc), file.path(folder, paste0(ch, ".rds")))
    rm(obs)
}
by_chromosome <- lapply(autosomes, function(ch) readRDS(file.path(folder, paste0(ch, ".rds"))))
direct <- rbindlist(lapply(by_chromosome, "[[", "rows"))
support <- rbindlist(lapply(by_chromosome, "[[", "support"))
qc <- rbindlist(lapply(by_chromosome, "[[", "qc"))
stopifnot(!anyDuplicated(direct, by = c("gene_id", "test", "fold", "arm")))
print(colSums(support[, -1]))
print(direct[, .N, by = .(test, fold, arm)])
saveRDS(direct, file.path(out, "direct_regions.rds"))
fwrite(qc, file.path(out, "count_check.tsv"), sep = "\t")
fwrite(support, file.path(out, "support.tsv"), sep = "\t")
cat("Saved", nrow(direct), "independently measured arms in", out, "\n")
