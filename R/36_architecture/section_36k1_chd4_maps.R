# 36_architecture/section_36k1_chd4_maps.R
# Which contacts can be compared with an independent P22 Chd4 loss study?
# Unit  one autosomal megabase contact in an individual Goodman library
# Inputs  GSE138822 SOFT, retained chromosome-pair blocks and 36a1 grid
# Outputs  36_architecture/tables/{chd4/,chd4_manifest.tsv,chd4_samples_source.tsv,
#          chd4_headers.tsv,chd4_blocks.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36k1_chd4_maps.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("shared/precision.R")
source("36_architecture/chd4_pixels.R")
setDTthreads(1L)
out <- "36_architecture/tables"
dir.create(file.path(out, "chd4"), showWarnings = FALSE)
work <- Sys.getenv("WORKROOT", "/data2/codex/work")
retained <- file.path(work, "retained/architecture")
blocks <- file.path(work, "scratch/architecture/chd4")
local_hic <- Sys.getenv("CHD4_HIC", "")
grid <- readRDS(file.path(out, "grid.rds"))
autosomes <- paste0("chr", 1:19)

# 36k1.1  Resolve genotype, tissue, age and library identity from GEO ------
# The 4 and 16 KiB probes retain the chromosome lists and resolutions.
# Neither contains an intact 500 kb contact matrix.
metadata <- readLines(gzfile(file.path(retained, "chd4.soft.gz")), warn = FALSE)
starts <- grep("^\\^SAMPLE = ", metadata)
ends <- c(starts[-1L] - 1L, length(metadata))
samples <- rbindlist(lapply(seq_along(starts), function(i) {
    text <- metadata[starts[i]:ends[i]]
    if (!any(startsWith(text, "!Sample_title = Hi-C"))) return(NULL)
    stopifnot(any(grepl("developmental stage: P22", text, fixed = TRUE)),
              any(grepl("tissue: Cerebellum", text, fixed = TRUE)))
    url <- sub("^!Sample_supplementary_file_1 = ftp:", "https:",
               grep("^!Sample_supplementary_file_1 = .*\\.hic$", text, value = TRUE))
    stopifnot(length(url) == 1L)
    id <- sub("^.*_([^_]+)[.]hic$", "\\1", basename(url))
    genotype <- if (startsWith(id,"ko")) "Chd4 cKO" else "control"
    stopifnot(any(grepl(paste("genotype/variation:", genotype), text, fixed = TRUE)))
    data.table(sample = id, accession = sub("^.* = ", "", text[1L]), genotype, age = "P22", url)
}))
stopifnot(identical(samples$sample, paste0(rep(c("wtRep","koRep"), each = 3L),1:3)))
print(samples[, .(sample, accession, genotype, age)])
probe <- file.path(retained, c("first_hic","chd4_header"))
headers <- rbindlist(lapply(probe, hic_header, grid = grid))
write_precise(samples, file.path(out, "chd4_samples_source.tsv"))
write_precise(headers, file.path(out, "chd4_headers.tsv"))

# 36k1.2  Assemble the 190 disjoint chromosome pairs in each library -------
# A supplied block contains zero-based, already centered addresses and
# counts. A full original file, if provided locally, enables the native
# 500 kb assignment and the direct conventional 1 Mb comparison.
manifest <- inputs <- list()
for (i in seq_len(nrow(samples))) {
    id <- samples$sample[i]
    path <- file.path(local_hic, basename(samples$url[i]))
    if (nzchar(local_hic)) {
        stopifnot(file.exists(path))
        print(hic_header(path, grid)[1])
    }
    packed <- integer(nrow(grid) * (nrow(grid) + 1L) / 2)
    for (a in seq_along(autosomes)) for (b in a:length(autosomes)) {
        ch1 <- autosomes[a]
        ch2 <- autosomes[b]
        audit <- b == a | b == a + 1L
        if (nzchar(local_hic)) {
            block <- native_block(path, ch1, ch2, grid, audit)
            file <- basename(path)
        } else {
            file <- paste0(id, "_", ch1, "_", ch2, ".npz")
            block <- read_npz(file.path(blocks, file))
        }
        keys <- as.integer(block$keys)
        counts <- as.integer(block$counts)
        right <- floor((sqrt(8 * keys + 1) - 1) / 2)
        left <- keys - right * (right + 1) / 2
        stopifnot(all(diff(keys) > 0), min(counts) > 0,
             all(grid$chrom[left + 1L] == ch1), all(grid$chrom[right + 1L] == ch2),
             all(packed[keys + 1L] == 0), is.finite(block$audit) == audit)
        if (audit) stopifnot(sum(counts) == block$audit)
        packed[keys + 1L] <- counts
        manifest[[length(manifest) + 1L]] <- data.table(sample = id, chr1 = ch1, chr2 = ch2,
                             pairs = sum(counts), check_1mb = as.numeric(block$audit), url = samples$url[i])
        inputs[[length(inputs) + 1L]] <- data.table(sample = id, chr1 = ch1, chr2 = ch2,
                  input = file, pixels = length(keys), native = nzchar(local_hic),
                  first = keys[1L], last = tail(keys, 1L))
    }
    saveRDS(packed, file.path(out, "chd4", paste0(id, ".rds")))
    cat("Saved", id, sum(packed), "autosomal contacts\n")
}
table <- rbindlist(manifest)
stopifnot(nrow(table) == 1140L, !anyDuplicated(table, by = c("sample","chr1","chr2")))
write_precise(table, file.path(out, "chd4_manifest.tsv"))
write_precise(rbindlist(inputs), file.path(out, "chd4_blocks.tsv.gz"))
cat("Saved", nrow(table), "chromosome-pair totals in", out, "\n")
