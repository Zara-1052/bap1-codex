# 37_nuclear/section_37c_coarsen.R
# Do the same P13 and adult samples support a finer test of enhancer contacts?
# Unit  one Hi-C library at 25 kb. Inputs  32b depth table and original 5 kb Coolers
# Outputs  37_nuclear/tables/lab25.tsv and twelve genome-wide balanced Coolers
# Working directory  research/R. Rscript 37_nuclear/section_37c_coarsen.R
# EC2, mariner R, hictk 2.2.0 and writable private TMPDIR

suppressPackageStartupMessages(library(data.table))
source("32_promoters/cooler.R")
source("shared/precision.R")
setDTthreads(1L)
hictk <- file.path(Sys.getenv("HICTK_PREFIX", "/home/ubuntu/miniconda3/envs/hictk"), "bin/hictk")
input <- "32_promoters/tables/map_depth.tsv"
out <- "37_nuclear/tables"
coolers <- file.path(out, "lab25")
dir.create(coolers, recursive = TRUE, showWarnings = FALSE)
system2(hictk, "--version")

# 37c.1  Keep both ages for every library label ----------------------------
# This order also identifies the original pilot pair, adult and P13 ctrl_M1.
samples <- fread(input)
setorder(samples, sample, -age)
samples[, path := file.path(coolers, paste0(age, "_", sample, ".cool"))]
stopifnot(nrow(samples) == 12L, !anyDuplicated(samples$path))
print(samples[, .(age, sample, total, path)])

# 37c.2  Sum 5 kb pixels and estimate whole-genome visibility --------------
# ICE here uses cis and trans pairs together. This differs from the separate
# cis-only adjustment for 5 kb contacts in 32a. hictk writes to a private copy.
coarsen_library <- function(source, destination) {
    clone <- file.path(tempdir(), paste0("input_", Sys.getpid(), ".cool"))
    candidate <- file.path(tempdir(), basename(destination))
    stopifnot(!file.exists(destination), !file.exists(candidate),
              file.copy(source, clone, overwrite = TRUE), file.size(source) == file.size(clone))
    steps <- list(
        c("zoomify", clone, candidate, "--resolutions", "25000", "--no-copy-base-resolution"),
        c("balance", "ice", candidate, "--mode", "gw", "--in-memory", "--threads", "1",
          "--name", "GW_ICE", "--rescale-weights", "--ignore-diags", "2",
          "--mad-max", "5", "--min-nnz", "10", "--min-count", "0",
          "--tolerance", "1e-5", "--max-iters", "500"))
    for (args in steps) {
        args <- c(args, "--tmpdir", tempdir())
        cat(hictk, paste(args, collapse = " "), "\n")
        stopifnot(system2(hictk, shQuote(args)) == 0L)
    }
    stopifnot(file.copy(candidate, destination, overwrite = FALSE))
}
# 37c.3  Counts survive the change of scale -------------------------------
# Compare all chromosomes and both totals. Excluded bins stay in the file
# with non-finite weights. Keep their number before selecting a common mask.
summarize_map <- function(row) {
    raw <- open_cooler(row$file)
    map <- open_cooler(row$path)
    on.exit({ raw$close(); map$close() })
    before <- cooler_index(raw, 5000L)
    after <- cooler_index(map, 25000L)
    field <- map[["bins/GW_ICE"]]
    weight <- cooler_values(field)
    stopifnot(all(before$chromosomes == after$chromosomes), all(before$lengths == after$lengths),
              before$total == row$total, after$total == row$total,
              isTRUE(reticulate::py_to_r(field$attrs[["converged"]])),
              !reticulate::py_to_r(field$attrs[["divisive_weights"]]),
              mean(is.finite(weight)) > .70)
    data.table(age = row$age, sample = row$sample, source = row$file, source_bytes = file.size(row$file),
               path = row$path, total = after$total, size = file.size(row$path),
               sha256 = digest::digest(file = row$path, algo = "sha256"),
               pixels = tail(after$first_pixel, 1), visible = sum(is.finite(weight)))
}
# Fresh run by default. After an interruption use the next row only after
# verifying each completed map. Each supplied earlier file is checked again.
first <- as.integer(Sys.getenv("HIC_25_START", "1"))
stopifnot(first %in% seq_len(nrow(samples) + 1L))
# A private input copy per worker isolates any writable file handles.
# Keep the default serial, since whole-genome ICE is memory intensive.
workers <- as.integer(Sys.getenv("HIC_25_WORKERS", "1"))
records <- parallel::mclapply(seq_len(nrow(samples)), function(i) {
    cat(i, samples$age[i], samples$sample[i], if (i >= first) "regenerating" else "completed earlier", "\n")
    if (i >= first) coarsen_library(samples$file[i], samples$path[i])
    record <- summarize_map(samples[i])
    print(record)
    record
}, mc.cores = workers, mc.preschedule = TRUE)
failed <- which(!vapply(records, is.data.frame, TRUE))
if (length(failed)) stop("Check library ", failed[1L], " ", records[[failed[1L]]])
write_precise(rbindlist(records), file.path(out, "lab25.tsv"))
cat("Saved count totals, paths and weights in", out, "\n")
