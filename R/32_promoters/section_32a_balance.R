# 32_promoters/section_32a_balance.R
# How uneven is the visibility of 5 kb bins in each of the twelve Hi-C libraries?
# Unit  one bin of the original mm10 Cooler, separately per sample and age
# Inputs  individual 5 kb .cool maps. Outputs  tables/ice/*_ice.rds and ice_diagnostics.tsv
# Working directory  research/R. Rscript 32_promoters/section_32a_balance.R
# Use mariner R, hictk 2.2.0 and a writable private TMPDIR on EC2.

suppressPackageStartupMessages({
    library(data.table)
    library(rhdf5)
})
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
hictk <- file.path(Sys.getenv("HICTK_PREFIX", "/home/ubuntu/miniconda3/envs/hictk"), "bin/hictk")
output <- "32_promoters/tables"
dir.create(file.path(output, "ice"), recursive = TRUE, showWarnings = FALSE)
libraries <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
system2(hictk, "--version")

# 32a.1  Attach one file to each library and retain its label -----------------
# The early filename says merged, but each file is still a separate library.
sources <- rbind(data.table(age = "adult", sample = libraries,
                      path = file.path(lab, "hic/cool/adult_reps", paste0(libraries, ".5000.raw.cool"))),
                 data.table(age = "P13", sample = libraries,
                      path = file.path(lab, "hic/cool/P13/reps", paste0(libraries, "_merged.5000.cool"))))
stopifnot(!anyDuplicated(sources$path), all(file.exists(sources$path)))
fwrite(sources, file.path(output, "cooler_sources.tsv"), sep = "\t")
print(sources)

# 32a.2  Estimate a balancing factor using only same-chromosome contacts -----
# Ignore the first two diagonals. The implementation can open a Cooler for
# writing even with --stdout, so the application sees only a private copy.
# Its native output will be tested against both conventions in 32b.
ice_weights <- function(path) {
    clone <- file.path(tempdir(), "local_input.cool")
    weights <- file.path(tempdir(), "native_factors.txt")
    stopifnot(file.copy(path, clone, overwrite = TRUE), file.size(path) == file.size(clone))
    args <- c("balance", "ice", "--mode", "cis", "--in-memory", "--threads", "2",
              "--ignore-diags", "2", "--mad-max", "5", "--min-nnz", "10",
              "--min-count", "0", "--tolerance", "1e-5", "--max-iters", "500",
              "--stdout", "--tmpdir", shQuote(tempdir()), shQuote(clone))
    cat(path, "\n", hictk, paste(args, collapse = " "), "\n")
    status <- system2(hictk, args, stdout = weights)
    if (status != 0L) stop("hictk failed for ", path)
    factor <- scan(weights, what = numeric(), quiet = TRUE)
    stopifnot(length(factor) == h5readAttributes(path, "/")$nbins)
    factor
}
# A clean run estimates all twelve weights. After an interrupted run, set
# HIC_ICE_START to the first unfinished row only after checking the earlier
# vectors. The execution log then distinguishes supplied and fresh vectors.
first <- as.integer(Sys.getenv("HIC_ICE_START", "1"))
stopifnot(first %in% seq_len(nrow(sources)))
first_weights <- ice_weights(sources$path[first])
print(summary(first_weights))

# 32a.3  Keep the original bin order, including invalid bins ------------------
summary_rows <- list()
for (i in seq_len(nrow(sources))) {
    tp <- sources$age[i]
    s <- sources$sample[i]
    path <- file.path(output, "ice", paste0(tp, "_", s, "_ice.rds"))
    if (i < first) {
        cat("Previously completed in this run:", path, "\n")
        w <- readRDS(path)
    } else {
        w <- if (i == first) first_weights else ice_weights(sources$path[i])
    }
    p <- quantile(w, c(.05, .5, .95), na.rm = TRUE, names = FALSE)
    summary_rows[[i]] <- data.table(age = tp, sample = s, finite = sum(is.finite(w)), n = length(w),
                                    p05 = p[1], p50 = p[2], p95 = p[3])
    print(summary_rows[[i]])
    if (i >= first) saveRDS(w, path)
}
fwrite(rbindlist(summary_rows), file.path(output, "ice_diagnostics.tsv"), sep = "\t")
cat("Saved all native balancing factors and quantiles in", output, "\n")
