# 38_gene_contacts/strand_counts.R
# Read the targeted strand archives without extracting files. Arrays use
# [CpG, strand, field, library]. 'p' is the forward C and 'm' is the
# complementary C opposite the G in the mm10 plus-strand CpG.
source("38_gene_contacts/sites.R")

archive_member <- function(file, member, bytes) {
    input <- unz(file, member, open = "rb")
    on.exit(close(input))
    block <- readBin(input, "raw", n = bytes + 1L)
    if (length(block) != bytes) stop("Unexpected record count in ", member)
    block
}
archive_metadata <- function(file) {
    size <- unzip(file, list = TRUE)
    n <- size$Length[match("manifest.json", size$Name)]
    jsonlite::fromJSON(rawToChar(archive_member(file, "manifest.json", n)))
}

# evoC stores little-endian unsigned 16-bit counts in site, strand, field
# order with the last axis changing fastest. Validate the two-strand sum
# against the archived digest of the site by field table in 32-bit form.
evoc_counts <- function(file, sample_id, sites, expected) {
    raw <- archive_member(file, paste0(sample_id, ".bin"), sites * 2L * 5L * 2L)
    values <- readBin(raw, "integer", n = sites * 2L * 5L, size = 2L, signed = FALSE, endian = "little")
    x <- aperm(array(values, dim = c(5L, 2L, sites)), c(3, 2, 1))
    total <- x[, 1, ] + x[, 2, ]
    bytes <- writeBin(as.integer(t(total)), raw(), size = 4L, endian = "little")
    digest <- digest::digest(bytes, algo = "sha256", serialize = FALSE)
    if (digest != expected) stop("Unexpected sum of the two strands for ", sample_id)
    depth <- x[, , 3] + x[, , 4]
    stopifnot(all(x[, , 1] + x[, , 2] <= x[, , 3]), all(depth <= x[, , 5]), all(rowSums(depth) > 0))
    x
}

# Each deep EM record has a 32-bit unsigned depth and a 16-bit percentage
# in hundredths of a percent. The depth is below 10,000, so half a
# percentage step is less than half a count. Check every recovered integer.
em_counts <- function(file, sample_id, sites) {
    raw <- archive_member(file, paste0(sample_id, ".bin"), sites * 2L * 6L)
    record <- matrix(raw, nrow = 6L)
    n <- readBin(as.vector(record[1:4, ]), "integer", n = sites * 2L, size = 4L, endian = "little")
    f <- readBin(as.vector(record[5:6, ]), "integer", n = sites * 2L, size = 2L,
                 signed = FALSE, endian = "little")
    stopifnot(all(n >= 0L), max(n) < 10000L)
    m <- as.integer(round(n * f / 10000))
    bad <- which(m > n | 2 * abs(10000 * m - n * f) > n)
    if (length(bad)) {
        i <- bad[1]
        print(data.frame(sample_id, i, depth = n[i], percent_x100 = f[i], modified = m[i]))
        stop("Rounded fraction is inconsistent with depth.")
    }
    aperm(array(c(m, n), dim = c(2L, sites, 2L)), c(2, 1, 3))
}

# Each row is one preselected panel coordinate, including the overlap of
# the random background and the developmental tails. These are separate
# questions even when the same CpG qualifies for both.
read_strand_archives <- function(panel_path = "../investigations/direction/results/em_panel.parquet",
                                 keys_path = "../investigations/evoc_strands/extract/sites.tsv.gz",
                                 spec_path = "../investigations/evoc_strands/extract/spec.json",
                                 evoc_path = "../investigations/evoc_strands/input/evoc_strands.zip",
                                 em_path = "../investigations/em_strands/input/cg_strands.zip",
                                 library_path = "38_gene_contacts/tables/libraries.tsv",
                                 donor_path = "01_measurements/tables/deep_EM_evoC.tsv") {
    pools <- fread(library_path)
    bridge <- fread(donor_path)
    stopifnot(nrow(bridge) == 24L, !anyDuplicated(bridge$tag), all(table(bridge$sample) == 3L))
    links <- unique(bridge[, .(sample, em_sample)])
    stopifnot(!anyDuplicated(links$sample), !anyDuplicated(links$em_sample), nrow(links) == 8L)
    links <- links[match(pools[stage == "adult", sample_id], sample)]
    expected_tags <- pools[stage == "adult", paste0(ifelse(condition == "control", "ctrl", "mut"),
                            "_", toupper(substr(sex, 1, 1)), batch)]
    stopifnot(identical(links$em_sample, expected_tags), identical(pools$offset, 0:15))
    key <- fread(keys_path)
    panel <- if (endsWith(panel_path, ".rds")) as.data.table(readRDS(panel_path)) else as.data.table(read_parquet(panel_path))
    n <- nrow(panel)
    spec <- jsonlite::fromJSON(spec_path, simplifyVector = FALSE)
    meta_ev <- archive_metadata(evoc_path)
    meta_em <- archive_metadata(em_path)
    panel_hash <- digest::digest(keys_path, file = TRUE, algo = "sha256")
    stopifnot(n == nrow(key), n == spec$targets, n == meta_ev$targets, n == meta_em$targets,
              identical(panel$chrom, key$chrom), all(panel$pos0 == key$base - 1L),
              all(panel$start == panel$pos0 %/% 500L * 500L), !anyDuplicated(key),
              panel_hash == spec$panel, meta_ev$panel == panel_hash, meta_em$panel_sha256 == panel_hash,
              meta_ev$layout == "site, strand (+ then -), field, C order",
              identical(meta_ev$fields, c("num_mc", "num_hmc", "num_modc", "num_c", "num_total")),
              meta_em$format == "mm10_forward_C_1based_F_then_R_uint32_n_uint16_freqC_x100_le")
    hashes <- unlist(lapply(spec$datasets, function(x) setNames(unlist(x$expected), unlist(x$samples))))
    stopifnot(setequal(names(hashes), pools$sample_id), !anyDuplicated(names(hashes)))
    strands <- c("p", "m")
    ev <- array(0L, dim = c(n, 2L, 5L, 16L),
        dimnames = list(NULL, strands, c("M", "H", "T", "C", "total"), pools$sample_id))
    em <- array(0L, dim = c(n, 2L, 2L, 8L), dimnames = list(NULL, strands, c("mod", "n"), expected_tags))
    for (id in pools$sample_id) ev[, , , id] <- evoc_counts(evoc_path, id, n, hashes[[id]])
    for (id in expected_tags) em[, , , id] <- em_counts(em_path, id, n)
    files <- c(panel_path, keys_path, spec_path, evoc_path, em_path)
    sources <- data.table(path = files, bytes = file.size(files),
        sha256 = vapply(files, digest::digest, "", file = TRUE, algo = "sha256"))
    list(panel = panel, pools = pools, bridge = bridge, evoc = ev, em = em, sources = sources)
}
