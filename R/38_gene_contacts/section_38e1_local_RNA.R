# 38_gene_contacts/section_38e1_local_RNA.R
# Can nuclear RNA vary along a gene, and how much does bin width matter?
# Unit  one aligned RNA fragment per 5 kb bin in each of 14 adult libraries
# Inputs  34a BAM identities, chromosome lengths and 25 kb counts, featureCounts
# Outputs  tables/rna_5kb_counts.tsv.gz, rna_counts_qc.tsv, rna_bams.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38e1_local_RNA.R
# The alignment-based assignment can also be inspected in 38e2.

source("38_gene_contacts/sites.R")
source("shared/precision.R")
out <- gene_table_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rna <- "34_regional/tables"
libraries <- fread(file.path(rna, "rna_bin_library_map.tsv"))
prior <- fread(file.path(rna, "rna_bin_counts.tsv.gz"))
count_tool <- file.path(Sys.getenv("CLEAVE_PREFIX", "/home/ubuntu/miniconda3/envs/cleave"), "bin/featureCounts")
bin_bp <- 5000L
threads <- 2L
minimum_mapq <- 30L

# 38e.1  Tile the autosomes without restricting to known genes ----------------
# These short intervals replace the 25 kb annotation before assigning pairs.
# Include the last partial bin. SAF numbers bases starting at one.
samples <- libraries$te_sample
stopifnot(identical(samples, paste0("RNAseqLate", rep(c("Ctrl", "Mut"), each = 7), rep(1:7, 2))),
          all(file.exists(libraries$path)), all(samples %in% names(prior)))
lengths <- prior[, .(bp = max(end)), by = chrom]
grid <- lengths[, .(start = seq.int(0L, bp - 1L, by = bin_bp)), by = chrom]
grid[, end := pmin(start + bin_bp, lengths$bp[match(chrom, lengths$chrom)])]
grid[, id := paste0(chrom, "_", start)]
saf <- grid[, .(GeneID = id, Chr = chrom, Start = start + 1L, End = end, Strand = "+")]
print(saf[Chr == "chr9"][c(1, 2, .N)])

# 38e.2  Use the same paired, unstranded, largest-overlap rule as 34a --------
# Reads spanning two neighboring bins can change assignment or become a tie.
# Work in a private writable directory, keeping all BAMs read-only.
annotation <- file.path(tempdir(), "rna5.saf")
result <- file.path(tempdir(), "rna5.tsv")
fwrite(saf, annotation, sep = "\t", quote = FALSE)
settings <- c("-p", "--countReadPairs", "-B", "-Q", minimum_mapq, "--largestOverlap",
              "-F", "SAF", "-a", shQuote(annotation), "-s", "0", "--tmpDir", shQuote(tempdir()),
              "-T", threads, "-o", shQuote(result), shQuote(libraries$path))
count_fragments <- function(tool, args) {
    here <- setwd(tempdir())
    on.exit(setwd(here))
    system2(tool, args)
}
system2(count_tool, "-v")
cat(count_tool, paste(settings, collapse = " "), "\n")
if (count_fragments(count_tool, settings) != 0L) stop("5 kb fragment assignment failed")
assigned <- fread(result, skip = "Geneid")
qc <- fread(paste0(result, ".summary"))
stopifnot(identical(assigned$Geneid, saf$GeneID), identical(assigned$Chr, saf$Chr),
          identical(assigned$Start, saf$Start), identical(assigned$End, saf$End),
          identical(assigned$Strand, saf$Strand), identical(names(assigned)[-(1:6)], libraries$path))
setnames(assigned, libraries$path, samples)
setnames(qc, libraries$path, samples)
counts <- cbind(grid[, .(chrom, start, end)], assigned[, ..samples])
stopifnot(all(colSums(counts[, ..samples]) == unlist(qc[Status == "Assigned", ..samples])))
print(qc[, c("Status", samples[1], samples[8]), with = FALSE])
fwrite(counts, file.path(out, "rna_5kb_counts.tsv.gz"), sep = "\t")
fwrite(qc, file.path(out, "rna_counts_qc.tsv"), sep = "\t")

# 38e.3  Do sums of the five sub-bins recover the 25 kb fragment count? ------
# Expect close agreement and fewer assigned fragments at finer resolution.
# The log1p transformation is only for this correlation.
rebin <- counts[, lapply(.SD, sum), by = .(chrom, start = start %/% 25000L * 25000L), .SDcols = samples]
stopifnot(identical(rebin$chrom, prior$chrom), all(rebin$start == prior$start))
qc_bins <- rbindlist(lapply(seq_along(samples), function(i) {
    id <- samples[i]
    x <- rebin[[id]]
    y <- prior[[id]]
    path <- libraries$path[i]
    digest <- strsplit(system2("sha256sum", shQuote(path), stdout = TRUE), " ")[[1]][1]
    data.table(sample = id, bam = path, log1p_r = cor(log1p(x), log1p(y)),
        assigned_5kb = sum(x), assigned_25kb = sum(y), bytes = file.size(path), sha256 = digest)
}))
print(qc_bins[, .(sample, log1p_r, assigned_5kb, assigned_25kb, difference = assigned_5kb - assigned_25kb)])
write_precise(qc_bins, file.path(out, "rna_bams.tsv"))
cat("Saved every 5 kb count and the resolution checks in", out, "\n")
