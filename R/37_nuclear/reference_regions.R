# 37_nuclear/reference_regions.R
# Shared mm10 coordinate checks and definitions for public panels.
source("shared/intervals.R")
autosomes <- paste0("chr", 1:19)
mask_root <- Sys.getenv("MARINER_REPO", "/data2/codex/repos/mariner_hi-c")
mm10_index <- fread("/data2/codex/work/reference_data/mm10.fa.fai", header = FALSE)
chromosome_length <- setNames(mm10_index$V2, mm10_index$V1)
read_mask <- function(path) {
    m <- fread(file.path(mask_root, path), select = 1:3, header = FALSE)
    setnames(m, c("chrom", "start", "end"))
    as_bed_ranges(m)
}
cre_mask <- read_mask("tads/cre_artifact_blacklist.bed")
artifact_mask <- read_mask("abc/reference/mm10_merged_blacklist.bed")

# Only the left edge moves when passing [start,end) to GRanges.
annotate_regions <- function(x) {
    stopifnot(!anyNA(x$chrom), all(x$chrom %in% c(autosomes, "chrX", "chrY")),
              all(x$start == floor(x$start) & x$start >= 0),
              all(x$end == floor(x$end) & x$end > x$start & x$end <= chromosome_length[x$chrom]))
    x[, c("start", "end") := .(as.integer(start), as.integer(end))]
    x[, c("width", "center", "autosomal") := .(end - start, (start + end) %/% 2L, chrom %in% autosomes)]
    r <- as_bed_ranges(x)
    x[, cre := GenomicRanges::countOverlaps(r, cre_mask, ignore.strand = TRUE) > 0L]
    x[, artifact := GenomicRanges::countOverlaps(r, artifact_mask, ignore.strand = TRUE) > 0L]
    x[, clean := !cre & !artifact]
    x
}
# Join touching or overlapping spans within a panel. The number of
# contributing spreadsheet rows can exceed one even at a unique locus.
merge_regions <- function(regions) {
    m <- GenomicRanges::reduce(as_bed_ranges(regions), min.gapwidth = 1L, with.revmap = TRUE)
    data.table(chrom = as.character(GenomicRanges::seqnames(m)),
               start = IRanges::start(m) - 1L, end = IRanges::end(m),
               n_intervals = lengths(m$revmap))[order(chrom, start)]
}

# Published columns before the first numeric row often contain group
# headings. Read the values separately so doubles retain their precision.
contact_windows <- function(file, panel, sheet, size) {
    stages <- c("P6", "P22", "d2", "d4", "d8", "d14", "d28")
    header <- readxl::read_xlsx(file, sheet = sheet, range = "A3:S3", col_names = FALSE,
                                col_types = "text", .name_repair = "unique_quiet")
    stopifnot(identical(unname(unlist(header[1, c(5:6, 15:19)])), stages))
    table <- readxl::read_xlsx(file, sheet = sheet, skip = 3L, col_names = FALSE, .name_repair = "unique_quiet")
    # Figure 4e and Extended Data 7e both begin with a blank column.
    # Anchor to B rather than trimming any further blank rows or columns.
    table <- as.data.table(table)
    stopifnot(identical(as.matrix(table[, 1:3]), unname(as.matrix(table[, 11:13]))) ||
              all(as.matrix(table[, 1:3]) == as.matrix(table[, 11:13])))
    selected <- table[, c(1:5, 14:18)]
    setnames(selected, c("chrom", "start", "end", stages))
    selected[, source_row := .I + 3L]
    selected[, locus := sprintf("%s%03d", panel, .I)]
    regions <- annotate_regions(selected)
    stopifnot(all(regions$width == size), all(regions$start %% 5000L == 0L),
              !anyDuplicated(regions, by = c("chrom", "start", "end")))
    print(rbindlist(lapply(stages, function(stage) {
        v <- regions[[stage]]
        data.table(panel, stage, finite = sum(is.finite(v)), median = median(v, na.rm = TRUE))
    })))
    regions
}
