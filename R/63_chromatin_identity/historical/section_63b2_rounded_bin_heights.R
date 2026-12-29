# 63_chromatin_identity/historical/section_63b2_rounded_bin_heights.R
# Why did an absolute integer check stop on an adult H3K4me3 track?
# Unit    A positive BigWig run in the 3 Mb inspection interval
# Inputs  63a library order and normalized laboratory BigWigs
# Outputs 63_chromatin_identity/historical/bin_heights.tsv
# Historical diagnostic. From research/R on EC2 in mariner_env run
# Rscript 63_chromatin_identity/historical/section_63b2_rounded_bin_heights.R

source("shared/formats.R")
source("63_chromatin_identity/track_counts.R")
out <- "63_chromatin_identity/historical"
libraries <- read.delim("63_chromatin_identity/tables/libraries.tsv")
tracks <- subset(libraries,source == "bigwig")
target <- "H3K4me3_260404_i23_adult_ctrl1"
chromosome <- "chr14"
left <- 30000000L
right <- 33000000L
bw <- reticulate::import("pyBigWig",convert = FALSE)

# 1. A fixed fractional error in a stored height causes a larger absolute
# deviation in a taller peak. For each track show where the two diagnostics
# reach their maxima. The original absolute threshold is unknown.
inspect_bins <- function(row) {
  file <- bw$open(row$path)
  on.exit(file$close())
  runs <- read_runs(file,chromosome,left,right)
  bins <- runs[runs[,3] > 0,,drop = FALSE]
  if (!nrow(bins)) stop("No positive bins in ",row$library)
  unit <- min(bins[,3])
  ratio <- bins[,3]/unit
  absolute <- abs(ratio-round(ratio))
  relative <- absolute/pmax(1,ratio)
  a <- which.max(absolute)
  r <- which.max(relative)
  data.frame(library = row$library,chrom = chromosome,positive_runs = nrow(bins),unit,
    absolute_start0 = bins[a,1],absolute_end0 = bins[a,2],height = bins[a,3],
    multiples = ratio[a],absolute = absolute[a],relative_at_peak = relative[a],
    relative_start0 = bins[r,1],relative_end0 = bins[r,2],max_relative = relative[r],
    above_revised_limit = sum(relative > 1e-5))
}
example <- inspect_bins(tracks[tracks$library == target, ])
print(example,digits = 12)

# 2. Preserve the reported input order. Quantify where the earlier stop
# occurred without applying an invented rejection rule to other libraries.
others <- tracks[tracks$library != target, ]
measurements <- lapply(seq_len(nrow(others)),function(i) inspect_bins(others[i, ]))
results <- do.call(rbind,c(list(example),measurements))
results <- results[match(tracks$library,results$library), ]
stopifnot(identical(results$library,tracks$library),!anyDuplicated(results$library))
row <- match(target,results$library)
cat("Observed stop at library",row,"of",nrow(results),"\n")
cat("Largest absolute deviation up to the preceding track",max(head(results$absolute,row-1L)),"\n")
cat("Largest relative error across all tracks",max(results$max_relative),"\n")
print(results[which.max(results$absolute), ])
readr::write_tsv(results,file.path(out,"bin_heights.tsv"))
cat("Saved every track maximum to",out,"\n")
