# 30_loops/section_30d_current.R
# How many gained or lost loops remain when every component uses its finest candidate?
# Unit  a cis loop at a single resolution within one age
# Inputs  lab 5 by 5 native raw windows, 30b candidate groups and two genomic masks
# Outputs  30_loops/tables/lab_{loops,eligibility,libraries,summary}.tsv[.gz]
# Working directory  research/R. Use diffHiC R for the lab version.
# Rscript 30_loops/section_30d_current.R
#
# The current lab snapshots use the finest candidate and include an extra
# left boundary base. Refit with and without that base to isolate its impact.
suppressPackageStartupMessages({
    library(edgeR)
    library(data.table)
    library(GenomicRanges)
})
source("30_loops/loop_model.R")
setDTthreads(1)
set.seed(42021)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
native <- file.path(lab, "hic/cool/edger_differential/loops_edger/results")
output <- "30_loops/tables"
cre <- fread(file.path(repos, "mariner_hi-c/tads/cre_artifact_blacklist.bed"), header = FALSE)
blacklist <- fread(file.path(lab, "workdir/Func_annotation_v2/250123blacklist.bed"), header = FALSE)
sample_names <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
genotype <- factor(sub("_M[1-3]$", "", sample_names), levels = c("ctrl", "mut"))
design <- model.matrix(~genotype)
rownames(design) <- sample_names
print(design)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")

# 30d.1  Recover raw central counts before excluding any rows ----------------
# Rows 2–4 and columns 2–4 are the nine cells around the native bin pair.
read_native_square <- function(age, kb) {
    prefix <- if (age == "P13") "P13_" else ""
    path <- file.path(native, sprintf("%sraw_5x5_native_%dkb.rds", prefix, kb))
    x <- readRDS(path)
    stopifnot(identical(x$reps, sample_names), x$res == kb * 1000L,
              identical(dim(x$arr), c(5L, 5L, nrow(x$loops), 6L)))
    square <- x$arr[2:4, 2:4, , , drop = FALSE]
    sums <- matrix(colSums(matrix(square, nrow = 9L), na.rm = TRUE), ncol = 6L)
    colnames(sums) <- sample_names
    loci <- as.data.table(x$loops)[, .(chr1 = as.character(seqnames1), start1, end1,
               chr2 = as.character(seqnames2), start2, end2, resolution = x$res,
               age, source_row = .I)]
    list(pairs = cbind(loci, as.data.table(sums)), missing = sum(is.na(square)),
         example = square[, , 1, 1])
}
adult_5kb <- read_native_square("adult", 5L)
print(adult_5kb$example)
print(adult_5kb$pairs[1])
first_flags <- flag_loop_arms(adult_5kb$pairs, cre, blacklist, legacy_start = TRUE)
first_kept <- with(first_flags, autosome & !first_mask & !second_mask)
first_fit <- fit_loop_counts(adult_5kb$pairs[first_kept], sample_names, genotype, design)
print(first_fit$weak)
print(first_fit$scales)
print(first_fit$tests[1])

# 30d.2  Repeat each within-resolution test under the two conventions ---------
# TMM and model fitting are recomputed for every eligible set because removing
# a row can change the scale and adjusted P value of a retained loop.
models <- exclusions <- summaries <- factors <- list()
for (tp in c("adult", "P13")) for (kb in c(5L, 10L, 25L)) {
    first <- tp == "adult" && kb == 5L
    x <- if (first) adult_5kb else read_native_square(tp, kb)
    # The independent audit fitted the BED group in component order. The
    # lab used chromosome order. Match each numerical fit to its own order.
    candidates <- fread(cmd = paste("gzip -cd", shQuote(file.path(output, paste0(tp, "_candidates.tsv.gz")))))
    chosen <- candidates[finest == TRUE & resolution == kb * 1000L]
    group <- chosen[x$pairs, on = .(chr1, start1, end1, chr2, start2, end2), cluster]
    stopifnot(!anyNA(group), !anyDuplicated(group), length(group) == nrow(chosen))
    x$pairs[, cluster := group]
    for (mask_version in c("lab", "bed")) {
        legacy <- mask_version == "lab"
        key <- paste(tp, kb, mask_version)
        flags <- flag_loop_arms(x$pairs, cre, blacklist, legacy_start = legacy)
        use <- with(flags, autosome & !first_mask & !second_mask)
        input <- x$pairs[use]
        if (!legacy) setorder(input, cluster, start1, start2)
        fit <- fit_loop_counts(input, sample_names, genotype, design)
        tests <- copy(fit$tests)
        tests[, mask := mask_version]
        models[[key]] <- tests
        exclusions[[key]] <- cbind(x$pairs, flags, mask = mask_version,
                                    low_count = x$pairs$source_row %in% fit$weak$source_row)
        factors[[key]] <- data.table(age = tp, kb, mask = mask_version, library = sample_names, fit$scales)
        summaries[[key]] <- data.table(age = tp, kb, mask = mask_version, n_input = nrow(x$pairs),
            missing = x$missing, masked = sum(!use), low = nrow(fit$weak), tested = nrow(tests),
            up = sum(tests$direction == "up_in_mutant"), down = sum(tests$direction == "down_in_mutant"),
            bcv = fit$bcv)
    }
}

# 30d.3  Keep distinct coordinate keys and version-specific row numbers -------
lab_tests <- rbindlist(models)
lab_tests[, loop_id := paste0("loop_", seq_len(.N)), by = .(age, mask)]
lab_tests[, span := abs(start2 - start1)]
summary_table <- rbindlist(summaries)
print(summary_table)
print(summary_table[, .(tested = sum(tested), gained = sum(up), lost = sum(down)), by = .(age, mask)])
fwrite(lab_tests, file.path(output, "lab_loops.tsv.gz"), sep = "\t")
fwrite(rbindlist(exclusions), file.path(output, "lab_eligibility.tsv.gz"), sep = "\t")
fwrite(rbindlist(factors), file.path(output, "lab_libraries.tsv"), sep = "\t")
fwrite(summary_table, file.path(output, "lab_summary.tsv"), sep = "\t")
cat("Saved tests, inclusion flags and TMM factors for both coordinate versions in", output, "\n")
