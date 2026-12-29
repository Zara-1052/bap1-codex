# 66_noncg/section_66q2_legacy_tracks.R
# Which per-peak BigWig signals entered the earlier GST analyses?
# Unit  each tested MeCP2 DiffBind region times one merged track
# Inputs  66q1 original peak order and 20 laboratory BigWigs
# Outputs  66_noncg/tables/legacy_tracks/{assay}_{group}.rds
# Working directory  research/R. Rscript 66_noncg/section_66q2_legacy_tracks.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
source("shared/formats.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy_tracks"
dir.create(out, showWarnings = FALSE)
folder <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"sdsc/bigwigs")
peaks <- readRDS("66_noncg/tables/legacy56/dmr_assignments.rds")$peaks
canonical <- c(paste0("chr",1:19),"chrX","chrY")
stem <- c(mecp2 = "MeCP2",cg_mc = "CG_mc",cg_hmc = "CG_hmc",k27me3 = "H3K27me3",k27ac = "H3K27ac",
          k119ub = "H2AK119ub",atac = "ATAC",k4me3 = "H3K4me3",k36me3 = "H3K36me3",k27me1 = "H3K27me1")
marks <- strsplit(Sys.getenv("NONCG_MERGED_TRACKS", paste(names(stem),collapse = ",")), ",", fixed = TRUE)[[1L]]
stopifnot(all(marks %in% names(stem)))
np <- reticulate::import("numpy", convert = FALSE)
pybw <- reticulate::import("pyBigWig", convert = FALSE)
full <- GRanges(peaks$Chr, IRanges(peaks$Start, peaks$End))
selected <- peaks$Chr %in% canonical
d <- peaks[selected, .(chr = Chr, start = Start - 1L, end = End)]
stopifnot(!anyDuplicated(d, by = c("chr","start","end")), all(d$start < d$end))
cat(length(full), "laboratory intervals and", nrow(d), "canonical intervals\n")

# 66q2.1  Recreate the historical direct genomic coverage summaries ---------
# The original R helper obtained signal from BigWig runs selected by the
# full interval list. A contig without any corresponding track stays NA.
coverage_means <- function(path) {
    intervals <- rtracklayer::import.bw(path, which = full)
    signal <- GenomicRanges::coverage(intervals, weight = "score")
    queries <- split(ranges(full), seqnames(full))
    shared <- intersect(names(signal), names(queries))
    measured <- viewMeans(Views(signal[shared], queries[shared]))
    result <- rep(NA_real_, length(full))
    for (ch in names(measured)) result[peaks$Chr == ch] <- as.numeric(measured[[ch]])
    result
}

# 66q2.2  Independently integrate all underlying runs on each chromosome
# with no interval-dependent query filter. Divide by the entire window
# width including uncovered bases. For a boundary inside a run only its
# covered length up to that position contributes.
direct_means <- function(path, name) {
    hash <- digest::digest(file = path, algo = "sha256")
    reader <- pybw$open(path)
    on.exit(reader$close())
    observed <- numeric(nrow(d))
    summary <- checks <- list()
    for (ch in sort(unique(d$chr), method = "radix")) {
        i <- which(d$chr == ch)
        left <- d$start[i]
        right <- d$end[i]
        x <- read_bigwig(path, ch)
        stopifnot(all(x$start < x$end), all(tail(x$start,-1L) >= head(x$end,-1L)))
        area <- (x$end - x$start) * x$value
        prefix <- c(0, array_from_file(np$cumsum(np$array(area), dtype = "float64")))
        integral <- function(edge) {
            index <- findInterval(edge, x$start, left.open = TRUE)
            take <- which(index > 0L)
            j <- index[take]
            value <- numeric(length(index))
            value[take] <- prefix[j] + (pmin(edge[take],x$end[j]) - x$start[j]) * x$value[j]
            value
        }
        y <- (integral(right) - integral(left)) / (right - left)
        observed[i] <- y
        # Reset the source generator per chromosome. Compare five regional
        # lookups with the independent total computed from whole runs.
        draw <- array_from_file(np$random$default_rng(102L)$integers(0L,length(y),size = 5L)) + 1L
        check <- vapply(draw, function(j) {
            p <- reader$intervals(ch,as.integer(left[j]),as.integer(right[j]))
            if (inherits(p,"python.builtin.NoneType") || is.null(p)) return(0)
            v <- array_from_file(np$asarray(p,dtype = "float64"))
            overlap <- pmin(right[j],v[,2]) - pmax(left[j],v[,1])
            sum(v[,3] * overlap) / (right[j] - left[j])
        }, 0)
        error <- max(abs(check - y[draw]))
        stopifnot(error < 1e-5)
        summary[[ch]] <- data.table(label = name, path, sha256 = hash, chrom = ch, n_intervals = nrow(x),
                    bp_measured = sum(x$end - x$start), size = attr(x, "chrom_length"),
                    n_queries = length(i), mean = mean(y), max_error = error)
        checks[[ch]] <- data.table(label = name, chrom = ch, start = left[draw], end = right[draw],
                     observed = y[draw], checked = check)
    }
    stopifnot(all(is.finite(observed)), min(observed) >= -1e-7)
    observed[observed < 1e-11] <- 0
    list(values = observed, summary = rbindlist(summary), checks = rbindlist(checks))
}

# 66q2.3  Keep both lineages. Their numerical differences can change
# classes at zero, even when the fit to the full data barely changes.
for (mark in marks) for (condition in c("ctrl","mut")) {
    name <- paste(mark,condition,sep = "_")
    if (startsWith(mark,"cg_")) {
        path <- file.path(folder, "methylation/merged", paste0(stem[mark], "_", condition, ".bw"))
    } else {
        group <- if (mark == "atac") condition else tools::toTitleCase(condition)
        path <- file.path(folder, paste0(stem[mark], group, ".bw"))
    }
    cat("Reading", path, "\n")
    historical <- coverage_means(path)
    comparison <- direct_means(path, name)
    discrepancy <- historical[selected] - comparison$values
    cat(name, sum(!is.finite(historical)), "unmeasured intervals, largest extraction difference",
        max(abs(discrepancy), na.rm = TRUE), "\n")
    saveRDS(list(historical = historical, direct = comparison$values, rows = which(selected),
                 summary = comparison$summary, checks = comparison$checks),file.path(out,paste0(name,".rds")))
    cat("Saved", name, "in", out, "\n")
    rm(historical, comparison)
    invisible(gc(FALSE))
}
