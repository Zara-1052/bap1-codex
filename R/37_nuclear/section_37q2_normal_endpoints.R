# 37_nuclear/section_37q2_normal_endpoints.R
# Which earlier or later regulatory sites are covered in normal whole cerebellum?
# Unit  an oriented mm10 read endpoint and its membership in each query interval
# Inputs  37q1 alignments, 37k1 atlas and Frank windows, 03b genes and near windows
# Outputs  37_nuclear/tables/frank_reads/*_counts.rds, frank_valid_reads.tsv,
#          frank_strand_spacing.tsv and frank_direct_counts.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37q2_normal_endpoints.R

suppressPackageStartupMessages(library(data.table))
source("shared/measurements.R")
source("37_nuclear/normal_reads.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
directory <- file.path(out, "frank_reads")
libraries <- fread(file.path(out, "frank_realignments.tsv"))
windows <- readRDS(file.path(out, "requests.rds"))
fai <- fread("/data2/codex/work/reference_data/mm10.fa.fai", header = FALSE)
sizes <- setNames(fai$V2, fai$V1)
np <- reticulate::import("numpy", convert = FALSE)
shifts <- c(all75 = 75L, q75 = 75L, dedup0 = 0L, dedup75 = 75L, dedup125 = 125L)

# 37q2.1  Keep the original query order for the direct count checks ---------
# A peak near window and an atlas site have equal width but separate keys.
# The gene analysis uses the complete body.
raw_panel <- function(label) {
    x <- read_panel(label, if (label == "genes") "body" else "near")
    data.table(chrom = x$chrom, center = x$center, panel = label, source_index = x$row, start = x$start, end = x$end)
}
queries <- rbind(
    windows[panel == "frank", .(chrom, center, panel, source_index, start, end)],
    windows[panel == "lineage", .(chrom, center, panel, source_index, start, end)],
    raw_panel("genes"), raw_panel("ring"), raw_panel("ub"), raw_panel("atac"))
stopifnot(!anyDuplicated(queries, by = c("panel", "source_index")),
          all(queries$start >= 0 & queries$end <= sizes[queries$chrom]))
print(queries[, .(queries = .N, smallest_bp = min(end - start), largest_bp = max(end - start)), by = panel])

# 37q2.2  Examine one chromosome and preserve orientation in deduplication --
# Retain one MAPQ >= 30 endpoint per distinct position and strand before
# shifting. all75 and q75 separately test inclusion of low quality reads
# and of repeated positions. Shifts are assumptions about fragment length.
count_endpoints <- function(row) {
    id <- row$accession
    stopifnot(digest::digest(file = row$path, algo = "sha256") == row$sha256)
    input <- if (endsWith(row$path, ".rds")) readRDS(row$path) else read_parquet(row$path)
    reads <- as.data.table(lapply(input, as.integer))
    stopifnot(nrow(reads) == row$autosomal, sum(reads$mapq >= 30L) == row$mapq30,
              all(reads$ch %in% 1:19), all(reads$reverse %in% 0:1), all(reads$span > 0),
              all(reads$span <= 65535L), all(reads$start >= 0L))
    rng <- np$random$default_rng(345027L + as.integer(sub("SRR", "", id)))
    counts <- matrix(0L, nrow(queries), length(shifts), dimnames = list(NULL, names(shifts)))
    denominators <- setNames(integer(length(shifts)), names(shifts))
    spacing <- integer(1001L)
    n_drawn <- 0L
    checks <- list()
    indices <- list()
    for (chr in sort(unique(queries$chrom), method = "radix")) {
        code <- as.integer(sub("chr", "", chr))
        a <- reads[ch == code]
        stopifnot(all(a$start + a$span <= sizes[chr]))
        ordered <- order(a$start, a$reverse, a$mapq, method = "radix")
        stopifnot(identical(ordered, seq_len(nrow(a))))
        endpoints <- read_endpoints(a, sizes[chr])
        if (chr == "chr1") print(head(cbind(a, endpoints)))
        profile <- strand_spacing(endpoints[distinct & !reverse, position],
                                  endpoints[distinct & reverse, position], rng)
        indices[[chr]] <- profile$index
        n_drawn <- n_drawn + profile$n
        spacing <- spacing + profile$histogram
        i <- which(queries$chrom == chr)
        bounds <- queries[i]

        # 37q2.3  Recount two random intervals in each branch by direct
        # inequality, including coordinates exactly on a boundary.
        for (method in names(shifts)) {
            keep <- if (startsWith(method, "dedup")) endpoints$distinct else if (method == "q75") {
                endpoints$high_quality
            } else rep(TRUE, nrow(endpoints))
            center <- endpoints$position[keep] + shifts[method] * endpoints$step[keep]
            points <- sort(center[center >= 0L & center < sizes[chr]])
            denominators[method] <- denominators[method] + length(points)
            counts[i, method] <- site_bounds(points, bounds$start, bounds$end)$n
            picks <- as.integer(array_from_file(rng$choice(as.integer(nrow(bounds)), 2L, replace = FALSE))) + 1L
            direct <- vapply(picks, function(k) sum(points >= bounds$start[k] & points < bounds$end[k]), 0L)
            stopifnot(all(counts[i[picks], method] == direct))
            checks[[paste(chr, method)]] <- cbind(data.table(accession = id, method),
                                                     bounds[picks], direct = direct)
        }
        cat(id, chr, nrow(a), "reads,", sum(endpoints$distinct), "distinct high-quality ends\n")
    }
    stopifnot(denominators["all75"] == row$autosomal, denominators["q75"] == row$mapq30)
    path <- file.path(directory, paste0(id, "_counts.rds"))
    saveRDS(cbind(queries, as.data.table(counts)), path)
    saveRDS(indices, file.path(directory, paste0(id, "_forward_positions.rds")))
    probes <- rbindlist(checks)
    summary <- data.table(accession = id, source = row$sha256, output = digest::digest(file = path, algo = "sha256"),
                          as.data.table(as.list(denominators)), reverse_spacing_n = n_drawn, direct = nrow(probes))
    list(summary = summary, spacing = spacing, probes = probes)
}

# 37q2.4  The diagnostic peak is descriptive. The registered calculation
# keeps a 75 bp shift even if strands do not suggest one fixed insert.
results <- lapply(seq_len(nrow(libraries)), function(i) count_endpoints(libraries[i]))
depth <- rbindlist(lapply(results, "[[", "summary"))
spacing <- data.table(distance = -500:500, as.data.table(setNames(lapply(results, "[[", "spacing"), libraries$accession)))
print(depth[, .(accession, all75, q75, dedup75, direct)])
print(spacing[distance >= 80 & distance <= 300, lapply(.SD, function(x) distance[which.max(x)]),
              .SDcols = libraries$accession])
fwrite(depth, file.path(out, "frank_valid_reads.tsv"), sep = "\t")
fwrite(spacing, file.path(out, "frank_strand_spacing.tsv"), sep = "\t")
fwrite(rbindlist(lapply(results, "[[", "probes")), file.path(out, "frank_direct_counts.tsv"), sep = "\t")
cat("Saved all five shift and endpoint definitions for four libraries in", directory, "\n")
