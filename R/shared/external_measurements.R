# shared/external_measurements.R
# Explicit request table and chromosome-by-chromosome measurement for sites
# defined outside the Bap1 data. For DNA and tracks see chapters 01–03.
source("shared/measurements.R")
source("shared/external_sites.R")

# Within each window index_anchor is the zero-based row in the chosen panel.
# NA radius means the original, variable-width interval.
external_windows <- function(sites, radii) {
  stopifnot(!anyNA(sites$center), all(sites$chrom %in% paste0("chr",1:19)))
  do.call(rbind, lapply(names(radii), function(name) {
    radius <- radii[[name]]
    bounds <- if (is.na(radius)) sites[c("chrom","start","end")] else around_center(sites, radius)
    data.frame(bounds, index_anchor = seq_len(nrow(sites)) - 1L, window = name)
  }))
}

# Use one read per library per chromosome for all requested window sizes.
# Return results in request order, including every region with zero common CpGs.
measure_external <- function(requests, tracks, bins, workers = 2L) {
  chromosomes <- unique(requests$chrom)
  sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[chromosomes]
  bad <- with(requests, start < 0 | end > sizes[chrom] | start >= end)
  if (any(bad)) {print(head(requests[bad, ])); stop("Outside mm10")}
  measure_chr <- function(chrom) {
    i <- which(requests$chrom == chrom)
    bounds <- requests[i, ]
    site <- read_sites(chrom)
    dna <- common_cpg_means(site, bounds$start, bounds$end)
    stopifnot(all(vapply(dna[-(1:2)], function(x) all(is.na(x) == (dna$ncg == 0)), TRUE)))
    signal <- chromatin_means(chrom, bounds$start, bounds$end, tracks, bins)
    stopifnot(all(vapply(signal, function(x) all(is.finite(x) & x >= -1e-6), TRUE)))
    cat(chrom, length(i), "windows,", sum(dna$ncg), "common site-window pairs\n")
    data.frame(request = i, dna, signal, check.names = FALSE)
  }
  by_chr <- parallel::mclapply(chromosomes, measure_chr, mc.cores = workers, mc.preschedule = FALSE)
  failed <- which(!vapply(by_chr, is.data.frame, TRUE))
  if (length(failed)) stop(chromosomes[failed[1]], " ", by_chr[[failed[1]]])
  result <- dplyr::bind_rows(by_chr)
  ord <- order(result$request)
  stopifnot(identical(result$request[ord], seq_len(nrow(requests))))
  data.frame(requests, result[ord, -1], check.names = FALSE, row.names = NULL)
}

save_windows <- function(measured, directory) {
  for (name in unique(measured$window)) {
    part <- measured[measured$window == name, ]
    stopifnot(all(part$index_anchor == seq_len(nrow(part)) - 1L))
    path <- file.path(directory, paste0(name, ".rds"))
    saveRDS(part, path)
    cat(path, nrow(part), "rows,", sum(part$ncg > 0), "with common CpGs\n")
  }
}
