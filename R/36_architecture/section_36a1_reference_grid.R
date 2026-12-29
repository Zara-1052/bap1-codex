# 36_architecture/section_36a1_reference_grid.R
# What part of the same contact can Dip-C and Hi-C measure?
# Unit  one mm10 window centered at an integer number of megabases
# Inputs  mm10 FASTA index, Tan CpG reference, 33g1 list of 100 kb maps
# Outputs  36_architecture/tables/{grid.rds,grid.tsv,libraries.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36a1_reference_grid.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/formats.R")
source("36_architecture/megabases.R")
setDTthreads(1L)
work <- Sys.getenv("WORKROOT", "/data2/codex/work")
out <- "36_architecture/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
reference <- file.path(work, "retained/architecture/mm10.cpg.1m.txt")
lengths_mm10 <- fread(file.path(work, "reference_data/mm10.fa.fai"), header = FALSE, select = 1:2,
                      col.names = c("chrom","bases"))
chromosomes <- paste0("chr", c(1:19, "X", "Y"))
libraries <- fread("33_compartments/tables/trans_sources.tsv")

# 36a1.1  Place the endpoints of a contact before scoring its partners -----
# The center of the first window is zero. Its left edge is negative.
# Keep incomplete windows for depth even when no CpG value was supplied.
genome <- lengths_mm10[match(chromosomes, chrom)]
grid <- genome[, .(center = seq.int(0L, as.integer((bases + 500000) %/% 1e6)) * 1000000L),
               by = .(chrom, bases)]
grid[, `:=`(idx = .I - 1L, start = center - 500000L, end = center + 500000L,
             aut = chrom %in% paste0("chr", 1:19))]
stopifnot(all(megabase_index(grid$chrom, grid$center, grid) == grid$idx))
print(grid[chrom == "chr1"][c(1L,2L,.N)])

# 36a1.2  Mark windows with a known partner composition -------------------
# The Tan sequence value measures CG / valid dinucleotides. It is unrelated
# to the fraction of these sites carrying a modification in any sample.
# The original TSV decoder differs by one bit at two positions. Keep the
# original binary values when adding thousands of partner fractions.
pandas <- reticulate::import("pandas", convert = FALSE)
sequence_cpg <- as.data.table(reticulate::py_to_r(pandas$read_csv(reference, sep = "\t", header = NULL,
                              names = list("chrom","center","cpg"))))
stopifnot(!anyDuplicated(sequence_cpg, by = c("chrom","center")),
          all(sequence_cpg$cpg >= 0 & sequence_cpg$cpg <= 1))
grid[sequence_cpg, on = .(chrom, center), cpg := i.cpg]
stopifnot(sum(is.finite(grid$cpg)) == nrow(sequence_cpg))
print(grid[, .(total = .N, with_reference = sum(is.finite(cpg))), by = aut])

# 36a1.3  Use individual libraries at both ages ---------------------------
# Group order will matter for every genotype and age contrast below.
ages <- c("P13", "adult")
samples <- paste0(rep(c("ctrl", "mut"), each = 3), "_M", 1:3)
design <- data.table(age = rep(ages, each = 6), sample = rep(samples, 2))
design[, id := paste(age, sample, sep = "_")]
design <- libraries[design, on = "id"]
stopifnot(nrow(design) == 12L, !anyNA(design))
print(design[, .(id, age, sample)])
saveRDS(grid, file.path(out, "grid.rds"))
write_precise(grid, file.path(out, "grid.tsv"))
write_precise(design, file.path(out, "libraries.tsv"))
cat("Saved mm10 windows and library order in", out, "\n")
