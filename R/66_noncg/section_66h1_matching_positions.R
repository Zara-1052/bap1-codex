# 66_noncg/section_66h1_matching_positions.R
# What changes if each mouse comparison uses only the same observed sites?
# Unit  one interval and pair of mice within EM-seq or WGBS
# Inputs  66d2 position arrays and 66e1 full interval list
# Outputs  66_noncg/paired/{chr}.h5 and per-chromosome direct comparisons
# Working directory  research/R. Rscript 66_noncg/section_66h1_matching_positions.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/shared_non_cg.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/paired"
dir.create(out, showWarnings = FALSE)
regions <- readRDS("66_noncg/tables/pilot_regions.rds")
autosomes <- paste0("chr", 1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS", paste(autosomes, collapse = ",")), ",", fixed = TRUE)[[1]]
h5 <- reticulate::import("h5py", convert = FALSE)
np <- reticulate::import("numpy", convert = FALSE)

# 66h1.1  Compare each mutant with both controls and retain the two
# within-genotype contrasts as a reference for between-library variation.
print(data.table(pair = pair_names[1:6], first = pilot_mice[comparison[,1]], second = pilot_mice[comparison[,2]]))
load_mouse <- function(ch, assay, id) {
    data <- read_pilot_sites(ch, paste(assay, id, sep = "_"))
    stopifnot(!is.unsorted(data$p, strictly = TRUE))
    data$c <- pair_code[data$c + 1L]
    data
}
pair_matrix <- function(ch, assay, panel, cuts, first, last, rng) {
    mice <- lapply(pilot_mice, function(id) load_mouse(ch, assay, id))
    dims <- c(nrow(panel), length(pair_names), length(pair_contexts))
    n <- array(0L, dims)
    delta <- array(0, dims)
    direct <- list()
    for (k in seq_len(nrow(comparison))) {
        a <- mice[[comparison[k,1]]]
        b <- mice[[comparison[k,2]]]
        ix <- common_positions(a$p, b$p)
        i <- ix$i
        j <- ix$j
        stopifnot(identical(a$c[i], b$c[j]))
        counts <- pair_totals(a$p[i], a$c[i], b$v[j] - a$v[i], cuts, first, last)
        n[, k, ] <- counts$n
        delta[, k, ] <- counts$d
        # Twelve independent in-interval lookups per pair. The log
        # records the exact selected coordinates, counts and errors.
        picks <- array_from_file(rng$integers(0L, nrow(panel), size = 12L)) + 1L
        direct[[k]] <- rbindlist(lapply(picks, function(r) {
            check <- direct_pair(a,b,panel$start[r],panel$end[r])
            error <- max(abs(check$d - counts$d[r, ]))
            stopifnot(all(check$n == counts$n[r, ]), error <= 1e-7)
            data.table(chr = ch, method = assay, pair = pair_names[k], row = panel$row[r],
               start = panel$start[r], end = panel$end[r], n = sum(check$n), max_error = error)
        }))
        cat(ch, assay, pair_names[k], length(i), "common sites\n")
        rm(ix, i, j, counts)
        invisible(gc(FALSE))
    }

    # 66h1.2  The stricter alternative requires agreement of all four masks.
    # For each common position subtract the two controls with weight 1/2
    # and add both mutants with the same weight.
    common <- mice[[1]]$p
    for (i in 2:4) {
        index <- common_positions(common, mice[[i]]$p)
        common <- common[index$i]
    }
    value <- numeric(length(common))
    for (i in 1:4) {
        track <- mice[[i]]
        j <- findInterval(common, track$p)
        stopifnot(all(track$p[j] == common))
        code <- track$c[j]
        if (i > 1L) stopifnot(identical(code, previous))
        previous <- code
        value <- value + if (i < 3L) -.5 * track$v[j] else .5 * track$v[j]
    }
    counts <- pair_totals(common, code, value, cuts, first, last)
    n[, 7L, ] <- counts$n
    delta[, 7L, ] <- counts$d
    cat(ch, assay, length(common), "sites observed in all four mice\n")
    list(n = n, d = delta, probes = rbindlist(direct))
}

# 66h1.3  Preserve exact row and axis definitions with the compressed arrays
run_chromosome <- function(ch) {
    panel <- regions[chr == ch]
    cuts <- sort(unique(c(0L, panel$start, panel$end, .Machine$integer.max)), method = "radix")
    first <- match(panel$start, cuts)
    last <- match(panel$end, cuts)
    rng <- np$random$default_rng(as.integer(1907L + match(ch, autosomes)))
    f <- h5$File(paired_path(ch), "w")
    on.exit(f$close())
    f$attrs$`__setitem__`("contexts", as.list(pair_contexts))
    f$attrs$`__setitem__`("comparisons", as.list(pair_names))
    write_region_matrix(f,"row",panel$row,"int32")
    probes <- list()
    for (method in pilot_methods) {
        result <- pair_matrix(ch, method, panel, cuts, first, last, rng)
        write_region_matrix(f, paste0(method,"/n"), result$n,"int32")
        write_region_matrix(f, paste0(method,"/d"), result$d,"float64")
        probes[[method]] <- result$probes
        rm(result)
        invisible(gc(FALSE))
    }
    rbindlist(probes)
}
for (ch in targets) {
    checks <- run_chromosome(ch)
    write_precise(checks, file.path(out,paste0(ch,"_probes.tsv")))
    cat("Saved paired counts and", nrow(checks), "direct tests for", ch, "\n")
}
