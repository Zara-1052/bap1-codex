# 34_regional/section_34a2_assignments.R
# When a spliced pair crosses bins, which interval gets the fragment?
# Unit  two mapped ends of one STAR alignment on an autosome
# Inputs  14 BAMs with BAI indexes, library identities and grid from 34a
# Outputs  tables/rna_by_blocks/ with counts and boundary diagnostics by sample
# Working directory  research/R. Rscript 34_regional/section_34a2_assignments.R
#
# This independent R assignment deliberately retains each boundary decision
# in memory for inspection. The featureCounts results are read in verification
# only. Read names do not appear in the saved fragment-level examples.
source("34_regional/rna_blocks.R")
folder <- "34_regional/tables"
out <- file.path(folder, "rna_by_blocks")
dir.create(out, showWarnings = FALSE)
libraries <- fread(file.path(folder, "rna_bin_library_map.tsv"))
grid <- fread(file.path(folder, "rna_bin_grid.tsv.gz"))
chromosomes <- paste0("chr", 1:19)
bin_bp <- 25000L
mapq <- 30L

# 34a.4  Inspect a spliced pair before repeating the assignment --------------
# The annotation endpoints are already on the full chromosome grid.
# Ties on covered bases are resolved by the number of supporting read ends.
# A remaining tie is ambiguous and contributes to neither region.
example_bp <- grid[chrom == "chr19", max(end)]
reads <- read_chromosome(libraries$path[1], "chr19", example_bp)
example <- assign_fragments(reads, "chr19", example_bp, bin_bp, mapq)
one_pair <- example$blocks$winners[length_ties > 1 & ties == 1, pair][1]
print(example$crossing[pair == one_pair, .(pair, start, cigar, flag)])
print(example$blocks$scores[pair == one_pair])
rm(reads)

# 34a.5  Repeat for all libraries and every autosomal bin -------------------
# No matching to a result count enters this calculation. The same QNAME
# may appear in several loci for NH>1, so exclude those alignments before
# pairing the unique alignments. Keep each mate's constituent CIGAR blocks.
# The default counts every library. To continue an interrupted extraction,
# specify the first unfinished row only after checking the earlier outputs.
first <- as.integer(Sys.getenv("HIC_RNA_START", "1"))
stopifnot(first %in% seq_len(nrow(libraries)))
for (i in seq.int(first, nrow(libraries))) {
    sample_id <- libraries$te_sample[i]
    path <- libraries$path[i]
    by_bin <- stats <- examples <- list()
    for (ch in chromosomes) {
        bins <- grid[chrom == ch]
        bp <- max(bins$end)
        if (i == 1L && ch == "chr19") {
            result <- example
        } else {
            reads <- read_chromosome(path, ch, bp)
            result <- assign_fragments(reads, ch, bp, bin_bp, mapq)
            rm(reads)
        }
        stopifnot(nrow(bins) == length(result$counts))
        by_bin[[ch]] <- data.table(bins[, .(chrom, start, end)], fragments = result$counts)
        winners <- result$blocks$winners
        stats[[ch]] <- data.table(sample = sample_id, chrom = ch, assigned = sum(result$counts),
            multimapped = result$multimapped, mapq = result$low_mapq, ties = result$ties,
            across_boundaries = result$boundary,
            solved_by_support = sum(winners$length_ties > 1L & winners$ties == 1L))
        sample_pairs <- head(winners[length_ties > 1L & ties == 1L, pair], 2L)
        examples[[ch]] <- result$blocks$scores[pair %in% sample_pairs][, chrom := ch]
        cat(sample_id, ch, "assigned", sum(result$counts), "ambiguous", result$ties, "\n")
    }
    fwrite(rbindlist(by_bin), file.path(out, paste0(sample_id, ".tsv.gz")), sep = "\t")
    fwrite(rbindlist(stats), file.path(out, paste0(sample_id, "_qc.tsv")), sep = "\t")
    fwrite(rbindlist(examples), file.path(out, paste0(sample_id, "_examples.tsv")), sep = "\t")
    cat("Saved block assignments for", sample_id, "\n")
}
