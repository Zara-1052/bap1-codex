# 31_panels/section_31a_peak_sets.R
# Which tested peaks enter the manuscript comparisons of marks with Hi-C?
# Unit  one DiffBind row, keyed by its inclusive full peak within age and assay
# Inputs  seven paper Output workbooks and the four complete adult test files
# Outputs  31_panels/tables/{workbooks,summit_widths,membership_differences}.tsv,
#          paper_peaks.rds and adult_tests.rds, retaining measurement precision
# Working directory  research/R. Rscript 31_panels/section_31a_peak_sets.R

suppressPackageStartupMessages({
    library(data.table)
    library(readxl)
})
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
excel <- file.path(lab, "hic/cool/paper/reference/diffbind/fullpeak_diffbind")
diffbind <- file.path(repos, "mariner_hi-c/peaks/diffbind")
output <- "31_panels/tables"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
marks <- c(K119ub = "H2AK119ub", K27ac = "H3K27ac", K27me3 = "H3K27me3", ATAC = "ATAC")
autosomes <- paste0("chr", 1:19)
full_peak <- c("Peak_Chr", "Peak_Start", "Peak_End")
fdr_limit <- .05

# 31a.1  Two coordinate systems in a single row ------------------------------
# The annotation occupies start/end. Peak_Start and Peak_End span the full
# test. Read physical cells A through N because dimensions in these workbooks
# can report A1 even for a sheet containing many thousands of rows.
paper_sheet <- function(age, mark) {
    file <- file.path(excel, sprintf("%s_%s_annotated.xlsx", age, marks[[mark]]))
    d <- as.data.table(read_xlsx(file, sheet = "Output", range = cell_cols("A:N")))
    stopifnot(identical(names(d)[1:8], c("seqnames", "start", "end", "width", "strand", full_peak)))
    d[, source_row := .I + 1L]
    cat(age, mark, nrow(d), "physical records,", sum(!d$Peak_Chr %in% autosomes), "outside chr1–19\n")
    d <- d[Peak_Chr %in% autosomes]
    if (anyDuplicated(d, by = full_peak)) {
        print(d[duplicated(d, by = full_peak)][1]); stop("Duplicate full peak in ", file)
    }
    stopifnot(all(d$Peak_Chr == d$seqnames), all(d$end - d$start + 1L == d$width),
              !anyNA(d$FDR), !anyNA(d$Fold))
    wrong <- d[FDR < fdr_limit & (Conc_mut - Conc_ctrl) * Fold <= 0]
    if (nrow(wrong)) { print(wrong[1]); stop("Fold direction conflict") }
    d[, sign := fifelse(FDR < fdr_limit, as.integer(sign(Fold)), 0L)]
    d
}
adult_ac <- paper_sheet("adult", "K27ac")
print(adult_ac[1])
print(adult_ac[, .N, by = sign])

# 31a.2  Account for all tested adult rows, including missing summits ---------
# A positive fold corresponds to greater mutant signal. A zero label means
# below the significance threshold and is a member of the comparison set.
read_tests <- function(mark) {
    stem <- if (mark == "ATAC") "ATAC_allATAC" else mark
    file <- file.path(diffbind, paste0(stem, "_diffbind_results_summit_appended_ap.txt"))
    d <- fread(file, na.strings = c("", "NA"))
    d[, source_row := .I + 1L]
    d <- d[Peak_Chr %in% autosomes]
    stopifnot(!anyDuplicated(d, by = full_peak), all(d$Peak_End - d$Peak_Start + 1L == d$width),
              !anyNA(d$FDR), d[FDR < fdr_limit, all((Conc_mut - Conc_ctrl) * Fold > 0)])
    d[, sign := fifelse(FDR < fdr_limit, as.integer(sign(Fold)), 0L)]
    d
}
all_ac <- read_tests("K27ac")
absent_ac <- all_ac[!adult_ac, on = full_peak]
print(absent_ac[, .(Peak_Chr, Peak_Start, Peak_End, Summit_Start, Fold, FDR, sign)])

# 31a.3  Join the two releases by full width, keeping unmatched rows ----------
paper <- list(adult = list(), P12 = list())
tests <- missing <- sizes <- counts <- list()
for (mark in names(marks)) {
    x <- if (mark == "K27ac") adult_ac else paper_sheet("adult", mark)
    y <- if (mark == "K27ac") all_ac else read_tests(mark)
    paper$adult[[mark]] <- x
    tests[[mark]] <- y
    if (mark != "ATAC") paper$P12[[mark]] <- paper_sheet("P12", mark)
    both <- merge(x, y, by = full_peak, all = TRUE, suffixes = c("", "_lab"))
    both[, assay := mark]
    both[, origin := fcase(is.na(source_row), "test_only", is.na(source_row_lab), "sheet_only", default = "both")]
    shared <- both[origin == "both"]
    missing[[mark]] <- both[origin != "both" | sign != sign_lab]
    counts[[mark]] <- data.table(assay = mark, sheet = nrow(x), diffbind = nrow(y), shared = nrow(shared),
        only_sheet = nrow(x) - nrow(shared), only_diffbind = nrow(y) - nrow(shared),
        missing_hits = both[origin == "test_only" & sign_lab != 0L, .N],
        differing_summits = shared[seqnames != Summit_Chr | start != Summit_Start | end != Summit_End, .N],
        different_calls = shared[sign != sign_lab, .N],
        max_Fold_error = max(abs(shared$Fold - shared$Fold_lab)),
        max_q_error = max(abs(shared$FDR - shared$FDR_lab)))
    summit_groups <- x[, .(labels = uniqueN(sign)), by = .(seqnames, start, end)]
    sizes[[mark]] <- data.table(assay = mark, n = nrow(x), min_width = min(x$width),
        max_width = max(x$width), wider = sum(x$width > 401L),
        unique_summits = nrow(summit_groups), multiple_labels = sum(summit_groups$labels > 1L))
}
print(rbindlist(counts))
print(rbindlist(sizes))
fwrite(rbindlist(counts), file.path(output, "workbooks.tsv"), sep = "\t")
fwrite(rbindlist(sizes), file.path(output, "summit_widths.tsv"), sep = "\t")
fwrite(rbindlist(missing), file.path(output, "membership_differences.tsv"), sep = "\t", na = "NA")
saveRDS(paper, file.path(output, "paper_peaks.rds"))
saveRDS(tests, file.path(output, "adult_tests.rds"))
cat("Saved tested intervals and differences under", output, "\n")
