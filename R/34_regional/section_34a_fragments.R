# 34_regional/section_34a_fragments.R
# How many adult nuclear RNA fragments map to each 25 kb bin?
# Unit  one aligned fragment per genomic bin per animal, on all 19 autosomes
# Inputs  independent RNA matching in 11, 14 STAR BAMs, mm10 lengths and featureCounts
# Outputs  tables/rna_bin_{counts.tsv.gz,qc.tsv,grid.tsv.gz,library_map.tsv}
# Working directory  research/R. Rscript 34_regional/section_34a_fragments.R
# EC2 stage. Keep TMPDIR on the private scratch volume.

suppressPackageStartupMessages({
    library(data.table)
    library(Rsamtools)
})
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
bam_folder <- Sys.getenv("RNA_BAM_DIR", file.path(lab, "rnaseq/mouse/aligned"))
count_tool <- file.path(Sys.getenv("CLEAVE_PREFIX", "/home/ubuntu/miniconda3/envs/cleave"), "bin/featureCounts")
output <- "34_regional/tables"
libraries <- paste0("RNAseqLate", rep(c("Ctrl", "Mut"), each = 7), rep(1:7, 2))
labels <- fread("11_workbooks/tables/adult_workbook_te_library_matches.tsv")
sizes <- fread(file.path(repos, "mariner_hi-c/peaks/mm10.chrom.sizes"),
               header = FALSE, col.names = c("chrom", "length"))
autosomes <- paste0("chr", 1:19)
bin_bp <- 25000L
mapq <- 30L
threads <- 3L
dir.create(output, recursive = TRUE, showWarnings = FALSE)

# 34a.1  Pair the BAM names with the experimental labels ---------------------
# Matching uses the same order in every downstream matrix. A replicate
# number is unique only within genotype. No sample is pooled for RNA.
stopifnot(setequal(labels$te_sample, libraries), all(labels$mutual_best), !anyDuplicated(labels$te_sample))
library_map <- labels[match(libraries, te_sample)]
library_map[, path := file.path(bam_folder, paste0(te_sample, "_Aligned.sortedByCoord.out.bam"))]
missing <- library_map[!file.exists(path)]
if (nrow(missing)) { print(missing[1]); stop("Missing aligned RNA library") }
sizes <- sizes[match(autosomes, chrom)]
for (path in library_map$path) {
    targets <- scanBamHeader(path)[[1]]$targets
    if (!all(targets[autosomes] == sizes$length)) stop("mm10 chromosome length mismatch for ", path)
}
print(library_map[, .(te_sample, workbook_sample, sex, age_days, condition)])
fwrite(library_map, file.path(output, "rna_bin_library_map.tsv"), sep = "\t")

# 34a.2  Cover each chromosome once, keeping the final partial interval -------
grid <- sizes[, .(start = seq.int(0L, length - 1L, by = bin_bp)), by = chrom]
grid[, end := pmin(start + bin_bp, sizes$length[match(chrom, sizes$chrom)])]
grid[, id := paste0(chrom, "_", start)]
# SAF uses inclusive endpoints. The start moves by one base and the end
# stays in the same numeric position as the BED-style exclusive right edge.
annotation <- grid[, .(GeneID = id, Chr = chrom, Start = start + 1L, End = end, Strand = "+")]
print(annotation[Chr == "chr1"][c(1, 2, .N)])
fwrite(grid, file.path(output, "rna_bin_grid.tsv.gz"), sep = "\t")

# 34a.3  Assign a read pair to the bin with greatest aligned coverage --------
# Require both ends mapped and at least one end reaching MAPQ 30. Use the
# unstranded setting. Exclude ties, multimappers and fragments outside the
# autosomes. See 34a2 for the underlying block-level calculation in R.
saf <- file.path(tempdir(), "autosomes.saf")
result <- file.path(tempdir(), "rna_bins.txt")
fwrite(annotation, saf, sep = "\t", quote = FALSE)
settings <- c("-p", "--countReadPairs", "-B", "-Q", mapq, "--largestOverlap",
              "-F", "SAF", "-a", shQuote(saf), "-s", "0", "--tmpDir", shQuote(tempdir()),
              "-T", threads, "-o", shQuote(result), shQuote(library_map$path))
system2(count_tool, "-v")
cat(count_tool, paste(settings, collapse = " "), "\n")
# Run in a private working directory because pairing may require temporary files.
count_fragments <- function(tool, args) {
    here <- setwd(tempdir())
    on.exit(setwd(here))
    system2(tool, args)
}
status <- count_fragments(count_tool, settings)
if (status != 0L) stop("featureCounts failed with exit ", status)
assigned <- fread(result, skip = "Geneid")
allocation <- fread(paste0(result, ".summary"))
stopifnot(identical(assigned$Geneid, annotation$GeneID), identical(assigned$Chr, grid$chrom),
          identical(assigned$Start, annotation$Start), identical(assigned$End, annotation$End),
          identical(names(assigned)[-(1:6)], library_map$path),
          identical(names(allocation)[-1L], library_map$path))
setnames(assigned, library_map$path, libraries)
setnames(allocation, library_map$path, libraries)
counts <- cbind(grid[, .(chrom, start, end)], assigned[, ..libraries])
stopifnot(all(colSums(counts[, ..libraries]) == unlist(allocation[Status == "Assigned", ..libraries])))
print(allocation[, c("Status", libraries[1], libraries[8]), with = FALSE])
fwrite(counts, file.path(output, "rna_bin_counts.tsv.gz"), sep = "\t")
fwrite(allocation, file.path(output, "rna_bin_qc.tsv"), sep = "\t")
cat("Saved the complete 25 kb grid and every assignment category in", output, "\n")
