# 30_loops/historical/section_30a_vc.R
# Which windows originally qualified as candidate loops, and what determined their ranking?
# One row per called pair of anchors, within age and resolution. Six libraries per pair.
# Inputs  mariner loop coordinates and extracted coverage-normalized (VC) 5 by 5 windows
# Output  30_loops/historical/{vc_windows,vc_models,vc_libraries,vc_summary}.tsv[.gz]
# Working directory  research/R. Use the mariner R 4.4.2 environment.
# Rscript 30_loops/historical/section_30a_vc.R
#
# Historical branch. These intensities are fractional, even when their sums look large.
# Do not use these tests to choose a resolution for a new genotype comparison.

suppressPackageStartupMessages({
    library(data.table)
    library(edgeR)
    library(rhdf5)
})
setDTthreads(1)
set.seed(313)
loops <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/loops/outputs")
runs <- c(adult = "250402-late_outputs", P13 = "250831-early_outputs")
resolutions_kb <- c(5L, 10L, 25L)
output <- "30_loops/historical"
libraries <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
genotype <- factor(sub("_M[1-3]$", "", libraries), levels = c("ctrl", "mut"))
design <- model.matrix(~genotype)
rownames(design) <- libraries
print(design)

# 30a.1  Recover a pair of coordinates and its two window sizes ----------------
# The first two dimensions in the R view of the HDF5 assay are loop and library.
# The input DGE object supplies one-based genomic ranges and library order only.
# Everything below uses the zero-based start and unchanged right edge of the BEDs.
read_vc_windows <- function(age, kb) {
    folder <- file.path(loops, runs[[age]], sprintf("res_%dkb", kb))
    md <- readRDS(file.path(folder, "05_metadata.rds"))
    annotations <- readRDS(file.path(folder, "06_edgeR_input.rds"))
    stopifnot(md$normalization == "VC", md$resolution == 1000 * kb,
              identical(unname(md$replicate_names), libraries),
              identical(rownames(annotations$samples), libraries),
              all(annotations$samples$group == genotype))
    pos <- as.data.table(annotations$genes)
    pos <- pos[, .(chr1 = as.character(chr1), start1 = start1 - 1L, end1,
                   chr2 = as.character(chr2), start2 = start2 - 1L, end2,
                   resolution = kb * 1000L, old_id = loop_id, age)]
    if (anyDuplicated(pos$old_id)) stop("Repeated loop ", pos$old_id[anyDuplicated(pos$old_id)])
    assay <- h5read(file.path(folder, "05_extractedassays.h5"), "assay001")
    stopifnot(identical(dim(assay), c(nrow(pos), 6L, 5L, 5L)), nrow(pos) == md$n_loops)
    # Both windows have one value per sample. Exclude NA pixels from the sum.
    count_pixels <- function(indices) {
        pixels <- assay[, , indices, indices, drop = FALSE]
        matrix(rowSums(matrix(pixels, ncol = length(indices)^2), na.rm = TRUE),
               nrow = nrow(pos), dimnames = list(pos$old_id, libraries))
    }
    list(coords = pos, five = count_pixels(1:5), three = count_pixels(2:4),
         missing = sum(is.na(assay)),
         fractional = sum(abs(assay - round(assay)) > 1e-6, na.rm = TRUE))
}

first_windows <- read_vc_windows("adult", 5L)
print(first_windows$coords[1])
print(rbind(five_by_five = first_windows$five[1, ], three_by_three = first_windows$three[1, ]))

# 30a.2  Filter weak pairs and refit the old ranking model --------------------
# Do this independently within resolution. The TMM denominator changes if
# weak windows are retained. The second coefficient is mutant minus control.
fit_vc <- function(windows) {
    all_pairs <- DGEList(windows$five, group = genotype)
    keep <- filterByExpr(all_pairs, group = genotype, min.count = 5,
                         min.total.count = 15, min.prop = 0.5)
    eligible <- all_pairs[keep, , keep.lib.sizes = FALSE]
    normalized <- calcNormFactors(eligible, method = "TMM")
    dispersed <- estimateDisp(normalized, design, robust = TRUE)
    model <- glmQLFit(dispersed, design, robust = TRUE)
    tests <- topTags(glmQLFTest(model, coef = 2), n = Inf, sort.by = "none")$table
    stopifnot(identical(rownames(tests), windows$coords$old_id[keep]))
    fitted <- cbind(windows$coords[keep], data.table(old_q = tests$FDR, old_p = tests$PValue,
                     old_fc = tests$logFC, old_logCPM = tests$logCPM, old_F = tests$F))
    list(keep = keep, tests = fitted, samples = normalized$samples, bcv = sqrt(dispersed$common.dispersion))
}
first_fit <- fit_vc(first_windows)
print(first_windows$coords[!first_fit$keep])
print(first_fit$tests[1])
print(first_fit$samples)

# 30a.3  Preserve rejected windows as well as all fitted candidates -----------
inputs <- models <- scales <- totals <- list()
for (age in names(runs)) for (kb in resolutions_kb) {
    key <- paste(age, kb)
    is_first <- age == "adult" && kb == 5L
    windows <- if (is_first) first_windows else read_vc_windows(age, kb)
    fits <- if (is_first) first_fit else fit_vc(windows)
    three <- as.data.table(windows$three)
    setnames(three, paste0("central_", libraries))
    inputs[[key]] <- cbind(windows$coords, as.data.table(windows$five), three, passed = fits$keep)
    models[[key]] <- fits$tests
    scales[[key]] <- data.table(age, kb, library = libraries, fits$samples, bcv = fits$bcv)
    used <- windows$five[fits$keep, , drop = FALSE]
    fractional <- abs(used - round(used)) > 1e-6
    totals[[key]] <- data.table(age, kb, input_rows = nrow(windows$five), n_nan = windows$missing,
        tested_rows = nrow(used), noninteger_pixels = windows$fractional, noninteger_sums = sum(fractional),
        n_fractional_rows = sum(rowSums(fractional) > 0))
}
vc_summary <- rbindlist(totals)
print(vc_summary)
fwrite(rbindlist(inputs), file.path(output, "vc_windows.tsv.gz"), sep = "\t")
fwrite(rbindlist(models), file.path(output, "vc_models.tsv.gz"), sep = "\t")
fwrite(rbindlist(scales), file.path(output, "vc_libraries.tsv"), sep = "\t")
fwrite(vc_summary, file.path(output, "vc_summary.tsv"), sep = "\t")
cat("Saved the 5 by 5 VC inputs, fitted statistics, normalizations and counts in", output, "\n")
