# 38_gene_contacts/section_38e2_read_blocks.R
# Which fragment assignments survive a boundary every 5 kb?
# Unit  STAR paired fragments in each library, including spliced reads
# Inputs  14 aligned RNA BAMs, sampled labels and mm10 endpoints from 34a
# Outputs  tables/rna_by_blocks/ chromosome counts and tie summaries
# Working directory  research/R. Rscript 38_gene_contacts/section_38e2_read_blocks.R

source("34_regional/rna_blocks.R")
out <- "38_gene_contacts/tables/rna_by_blocks"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
libraries <- fread("34_regional/tables/rna_bin_library_map.tsv")
lengths <- fread("34_regional/tables/rna_bin_grid.tsv.gz")[, .(bp = max(end)), by = chrom]
bin_bp <- 5000L
minimum_mapq <- 30L
first <- as.integer(Sys.getenv("GENIC_RNA_START", "1"))
stopifnot(first %in% seq_len(nrow(libraries)))
# Save completed chromosomes as well as whole libraries. Set a nonzero
# number only after verifying the interrupted library up to that point.
completed <- as.integer(Sys.getenv("GENIC_RNA_COMPLETED_CHR", "0"))
stopifnot(completed %in% 0:19)
blocks <- file.path(out, "chromosomes")
dir.create(blocks, showWarnings = FALSE)

# 38e.4  Return to the aligned blocks, independent of featureCounts ----------
# Apply the largest-covered-width rule in R with 5 kb boundaries. If two
# bins cover identical widths, count the supporting mates. A remaining tie
# is ambiguous. Keep counts by bin and a small worked example of ties.
for (i in seq.int(first, nrow(libraries))) {
    id <- libraries$te_sample[i]
    totals <- diagnostics <- examples <- list()
    for (ch in lengths$chrom) {
        bp <- lengths[chrom == ch, bp]
        saved <- file.path(blocks, paste0(id, "_", ch, ".rds"))
        if (i == first && match(ch, lengths$chrom) <= completed) {
            cat("Reading completed chromosome", saved, "\n")
            previous <- readRDS(saved)
            totals[[ch]] <- previous$bins
            diagnostics[[ch]] <- previous$diagnostics
            examples[[ch]] <- previous$examples
            stopifnot(identical(previous$id, id), identical(previous$chrom, ch),
                      nrow(previous$bins) == ceiling(bp / bin_bp))
            next
        }
        reads <- read_chromosome(libraries$path[i], ch, bp)
        assigned <- assign_fragments(reads, ch, bp, bin_bp, minimum_mapq)
        rm(reads)
        starts <- seq.int(0L, bp - 1L, by = bin_bp)
        stopifnot(length(starts) == length(assigned$counts))
        totals[[ch]] <- data.table(chrom = ch, start = starts, end = pmin(starts + bin_bp, bp),
                                   fragments = assigned$counts)
        winners <- assigned$blocks$winners
        diagnostics[[ch]] <- data.table(sample = id, chrom = ch, assigned = sum(assigned$counts),
            multimapped = assigned$multimapped, low_mapq = assigned$low_mapq, ties = assigned$ties,
            across_boundaries = assigned$boundary, solved_by_support = sum(winners$length_ties > 1L & winners$ties == 1L))
        example_pairs <- head(winners[length_ties > 1L, pair], 2L)
        examples[[ch]] <- assigned$blocks$scores[pair %in% example_pairs][, chrom := ch]
        saveRDS(list(id = id, chrom = ch, bins = totals[[ch]], diagnostics = diagnostics[[ch]],
                     examples = examples[[ch]]), saved)
        cat(id, ch, "assigned", sum(assigned$counts), "ambiguous", assigned$ties, "\n")
    }
    print(examples[[1]])
    fwrite(rbindlist(totals), file.path(out, paste0(id, ".tsv.gz")), sep = "\t")
    fwrite(rbindlist(diagnostics), file.path(out, paste0(id, "_qc.tsv")), sep = "\t")
    fwrite(rbindlist(examples), file.path(out, paste0(id, "_examples.tsv")), sep = "\t")
    cat("Saved 5 kb assignments for", id, "\n")
}
