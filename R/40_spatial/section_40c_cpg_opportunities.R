# 40_spatial/section_40c_cpg_opportunities.R
# Which cytosines contribute to each ATAC summit and which are missing?
# Unit: CpG occurrence within 5 kb of a selected adult ATAC summit.
# Inputs: 40a selection, 01b fraction grid and 01e pilot counts.
# Outputs: 40_spatial/sites/atac_chr*.rds, tables/site_support.tsv
# Working directory: research/R
# Rscript 40_spatial/section_40c_cpg_opportunities.R

source("40_spatial/center_and_flanks.R")
anchors <- selected_anchors("atac")
out <- "40_spatial/sites"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
pilot_ids <- c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")
radius <- 5000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))

# 1. For each peak index all reference CpGs in an inclusive centered
# window. Reference positions can be repeated at neighboring peaks.
# Keep the two row IDs separate. idx is zero-based within the selected
# set, row indexes the full autosomal ATAC table.
opportunities <- function(chr) {
  ids <- which(anchors$chrom == chr)
  center <- anchors$center[ids]
  site <- read_sites(chr)
  pilot <- readRDS(file.path("01_measurements/wgbs", paste0(chr, ".rds")))
  stopifnot(identical(site$pos, pilot$pos), identical(dimnames(pilot$counts)[[2]], pilot_ids),
            identical(dimnames(site$milli)[[2]], sample_ids))
  index <- site_bounds(site$pos, center - radius, center + radius + 1L)
  peak <- rep(seq_along(ids), times = index$n)
  position <- index$left[peak] + sequence(index$n)
  distance <- site$pos[position] - center[peak]
  complete <- site$common[position]
  stopifnot(all(abs(distance) <= radius),
    all(tabulate(peak[complete & abs(distance) <= 200], nbins = length(ids)) == anchors$n_core[ids]),
    all(tabulate(peak[complete & abs(distance) > 500 & abs(distance) <= 2000],
                 nbins = length(ids)) == anchors$n_flank[ids]))
  key <- data.frame(idx = ids[peak] - 1L, row = anchors$row[ids[peak]], pos = site$pos[position],
                    dist = distance, complete)
  # Each row points to a specific pair of 01b/01e records by reference
  # index. Save the links once without duplicating the 40 data columns.
  key$reference_index <- position
  saveRDS(key, file.path(out, paste0("atac_",chr,".rds")))
  cat(chr, nrow(key), "opportunities,", sum(complete), "complete\n")
  data.frame(chrom = chr, size = nrow(key), observed = sum(complete),
             distinct_sites = length(unique(position)), n_anchors = length(ids))
}
by_chr <- parallel::mclapply(chromosomes, opportunities, mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(by_chr, is.data.frame, TRUE))) stop("Inspect the failed chromosome in by_chr")
support <- do.call(rbind, by_chr)
data.table::fwrite(support, "40_spatial/tables/site_support.tsv", sep = "\t")
print(colSums(support[-1]))

# 2. Trace a single peak in the original measurements, including CpGs
# excluded for incomplete support. Values below are in thousandths.
anchor <- which(anchors$direction == "loss")[1]
chr <- anchors$chrom[anchor]
key <- readRDS(file.path(out, paste0("atac_",chr,".rds")))
example <- key[key$idx == anchor - 1L & abs(key$dist) <= 200, ]
positions <- example$reference_index
site <- read_sites(chr)
print(cbind(example, site$milli[positions, 1, ]))
cat("Saved all opportunity keys in", out, "\n")
