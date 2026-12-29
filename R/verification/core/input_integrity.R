# verification/core/input_integrity.R
# Can each source named by the final file audit still be identified on EC2?
# Unit: one observation in one manifest. Duplicated file names are intentional.
# Inputs: 23 original manifests, named files at the 2026 EC2 locations.
# Outputs: all rows and current file identities in verification/core.
# Working directory: research/R
# Rscript verification/core/input_integrity.R

library(data.table)
audit <- "verification/core"
repo <- "/data2/codex/repos"
manifests <- c(
    "results/core/region_sources.tsv", "results/core/cpg_sources.tsv",
    "results/core/individual_tracks.tsv", "results/core/wgbs_samples.tsv",
    paste0("investigations/", c(
        "contacts/results/input_index.tsv", "rna/tables/core_input_checksums.tsv",
        "noncg/results/deep_inputs.tsv", "noncg/results/pilot_inputs.tsv",
        "noncg/results/region_inputs.tsv", "assay_qc/inputs.tsv", "assay_qc/em_inputs.tsv",
        "nuclear/results/panel_inputs.tsv", "long_genes/results/junction_sources.tsv",
        "polycomb/results/k36_input_files.tsv", "polycomb/results/figure_s5_files.tsv",
        "polycomb/results/source_files.tsv", "polycomb/results/additional_inputs.tsv",
        "polycomb/results/quant_regions_inputs.tsv", "masking/results/reference_checks.tsv",
        "fragments/results/ATAC_sources.tsv", "fragments/results/H3K27ac_sources.tsv",
        "variant/results/bam_metadata.tsv", "long_genes/results/intron_bam.tsv")))
allowed <- c("/data2/rs_256", "/data/rs_256", "/media/rs_256", "/data2/codex/work",
             repo, "/data2/codex/research", "/home/ubuntu/cutruntools/assemblies")
threads <- 3L

# 1. Record the physical row before combining manifests. Keeping timestamps
# as strings prevents a double from erasing sub-microsecond differences.
read_manifest <- function(name) {
    tab <- fread(file.path("..", name), sep = "\t", colClasses = "character",
                 na.strings = c("NA", ""), quote = "")
    key <- intersect(c("path", "path_under_repos", "bam", "source", "file"), names(tab))[1]
    original <- tab[[key]]
    if (key == "path_under_repos") original <- file.path(repo, original)
    digest <- if ("sha256" %in% names(tab)) tab$sha256 else rep(NA_character_, nrow(tab))
    expected <- digest
    weak <- is.na(digest)
    if (any(weak)) {
        stopifnot(all(c("size", "mtime_ns") %in% names(tab)))
        expected[weak] <- paste(tab$size[weak], tab$mtime_ns[weak])
    }
    bad <- !grepl("^[0-9a-f]{64}$", expected) & !grepl("^[1-9][0-9]* [1-9][0-9]*$", expected)
    if (any(bad)) { print(tab[bad][1]); stop("Missing identity information in ", name) }
    data.table(manifest = name, row = 1L + seq_len(nrow(tab)), path = original,
               basis = ifelse(weak, "size_mtime", "sha256"), expected)
}
example <- read_manifest(manifests[1])
print(example[1])
entries <- rbindlist(lapply(manifests, read_manifest))
print(entries[, .(rows = .N, unique_paths = uniqueN(path)), by = basis])

# 2. Retain the address used in the review. The later lab reorganization is
# a separate lookup, only for an absent old path. Identity still needs testing.
entries[, found := sub("hic/cool/diffhic_troubleshoot/",
    "hic/cool/diffhic/diffhic_troubleshoot/", path, fixed = TRUE)]
entries[, found := sub("hic/cool/megaenhancer_report/",
    "hic/cool/exploratory/megaenhancer_report/", found, fixed = TRUE)]
entries[, relocated := as.integer(found != path)]
entries[, current := found]
check_path <- function(paths) {
    if (any(grepl("(^|/)[.][.](/|$)|bioinfo-resources|preflight|credentials", paths)))
        stop("Unexpected path component")
    within <- function(x, roots) Reduce("|", lapply(roots, function(root) startsWith(x, paste0(root, "/"))))
    if (!all(within(paths, allowed))) stop("Unexpected original source")
    resolved <- normalizePath(paths, mustWork = FALSE)
    safe <- within(resolved, normalizePath(allowed, mustWork = FALSE))
    if (!all(safe)) stop("Unexpected file destination ", paths[which(!safe)[1]])
}
check_path(entries$path)
check_path(entries$found)
absent <- !file.exists(entries$found)
entries[absent, current := sub("diffhic/diffhic_troubleshoot/",
    "edger_differential/loops_edger/", found, fixed = TRUE)]
entries[absent, current := sub("diffhic_3x3_loops_", "edger_3x3_loops_", current, fixed = TRUE)]
check_path(entries$current)
print(entries[current != found, .(path, found, current)][1])

# 3. Use GNU stat for nanosecond file times. Check inode and status change time
# on both sides of the read. Do not use an earlier digest cache for this test.
file_stamp <- function(paths) {
    fields <- system2("stat", c("-L", "--printf", shQuote("%s|%Y|%y|%i|%z\\n"),
                                "--", shQuote(paths)), stdout = TRUE)
    stopifnot(length(fields) == length(paths))
    stamp <- fread(text = paste(fields, collapse = "\n"), sep = "|", header = FALSE,
                   colClasses = "character", col.names = c("size", "seconds", "time", "inode", "ctime"))
    stamp[, mtime_ns := paste0(seconds, sub(".*[.]([0-9]{9}) .*", "\\1", time))]
    stamp[, .(size, mtime_ns, inode, ctime)]
}
files <- unique(entries[file.exists(current), .(current)])
files[, needs_hash := current %in% entries[basis == "sha256", current]]
before <- file_stamp(files$current)
targets <- files[needs_hash == TRUE, current]
cat(sprintf("Reading %d unique files, %.3f GB\n", length(targets),
            sum(as.numeric(before$size[files$needs_hash]))/1e9))
# A rerun starts clean by default. An interrupted pass may name its own
# checkpoint folder to verify and continue it. A changed stamp is a new read.
folder <- Sys.getenv("BAP1_AUDIT_RECEIPTS", tempfile("source_audit_"))
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
cat("Reading digest receipts only within", folder, "\n")
hash_one <- function(i) {
    path <- files$current[i]
    stamp <- c(path, unlist(before[i], use.names = FALSE))
    slot <- file.path(folder, sprintf("%04d_%s.rds", i,
                    digest::digest(stamp, algo = "sha256")))
    if (file.exists(slot)) {
        receipt <- readRDS(slot)
        stopifnot(identical(stamp, receipt$stamp), grepl("^[0-9a-f]{64}$", receipt$sha))
        return(receipt$sha)
    }
    value <- system2("sha256sum", c("--", shQuote(path)), stdout = TRUE)
    stopifnot(length(value) == 1L, grepl("^[0-9a-f]{64} ", value))
    sha <- substr(value, 1L, 64L)
    pending <- tempfile("uncommitted_", tmpdir = folder)
    saveRDS(list(stamp = stamp, sha = sha), pending)
    stopifnot(file.rename(pending, slot))
    if (as.numeric(before$size[i]) > 5e8 || i %% 100 == 0)
        cat("Read row", i, before$size[i], "bytes\n")
    sha
}
indices <- which(files$needs_hash)
# Read large files first, distributing them across workers.
indices <- indices[order(-as.numeric(before$size[indices]))]
sha <- parallel::mclapply(indices, hash_one, mc.cores = threads)
stopifnot(all(vapply(sha, function(h) is.character(h) && length(h) == 1L, logical(1))))
sha <- unlist(sha)[match(targets, files$current[indices])]
after <- file_stamp(files$current)
changed <- Reduce("|", Map("!=", before, after))
if (any(changed)) { print(files[changed]); stop("Source changed during the audit") }
files[, sha256 := unlist(sha)[match(current, targets)]]
files <- cbind(files, after)
fwrite(files, file.path(audit, "input_files.tsv"), sep = "\t", na = "")

# 4. A metadata match is weaker than content identity. Missing paths stay
# visible even when a snapshot can still support analysis elsewhere.
entries[files, on = "current", c("size", "mtime_ns", "observed") :=
            list(i.size, i.mtime_ns, i.sha256)]
entries[basis == "size_mtime" & !is.na(size), observed := paste(size, mtime_ns)]
entries[, status := fcase(is.na(size), "missing", observed == expected, "match", default = "different")]
print(entries[, .N, by = .(basis, relocated, later_move = current != found, status)])
print(entries[status != "match", .(manifest, row, current, status)])
fwrite(entries, file.path(audit, "input_identity.tsv"), sep = "\t", na = "")
cat("Saved all source observations and file stamps in", audit, "\n")
