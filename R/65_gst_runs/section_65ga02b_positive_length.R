# 65_gst_runs/section_65ga02b_positive_length.R
# Which mapped end represents the chromosome 19 fragment in adult control 1?
# Unit    A positive-length GST template from the September controls
# Inputs  65ga01 library key, one laboratory BAM and the matching 66n1 HDF5 group
# Outputs 65_gst_runs/tables/chr19_positive_lengths.tsv
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65ga02b_positive_length.R

suppressPackageStartupMessages(library(Rsamtools))
source("65_gst_runs/input_tables.R")
source("66_noncg/GST_fragments.R")
track <- "adult_gst_ctrl_250917_1"
chromosome <- "chr19"
minimum_mapq <- 30L
libraries <- gst_libraries()
control <- libraries[libraries$track == track, ]
stopifnot(nrow(control) == 1L)
print(control[c("track","bam","h5")])

# 65ga02b.1  Compare the template sign with the read number
# Restrict to primary, proper pairs with both reads mapped to chr19.
# One mate has positive template length. That end supplies this MAPQ,
# whether it was sequenced first or second. Keep duplicate coordinates.
size <- scanBamHeader(control$bam)[[1]]$targets[chromosome]
region <- GenomicRanges::GRanges(chromosome,IRanges::IRanges(1L,size))
request <- ScanBamParam(which = region,what = c("qname","flag","pos","mpos","mrnm","mapq","isize"))
ends <- as.data.frame(scanBam(control$bam,param = request)[[1]])
eligible <- with(ends,bitwAnd(flag,3L) == 3L & bitwAnd(flag,0x90cL) == 0L & mrnm == chromosome)
eligible[is.na(eligible)] <- FALSE
selected <- eligible & ends$isize > 0L
print(table(eligible,template_sign = sign(ends$isize)))
pairs <- ends[selected, ]
pairs$read_number <- ifelse(bitwAnd(pairs$flag,0x40L) != 0L,1L,2L)
pairs$start0 <- pmin(pairs$pos,pairs$mpos)-1L
pairs$end0 <- pairs$start0+pairs$isize
pairs <- pairs[order(pairs$start0,pairs$end0,-pairs$mapq), ]
pairs$first_at_position <- !duplicated(pairs[c("start0","end0")])
pairs$passes <- pairs$mapq >= minimum_mapq
print(ends[ends$qname == pairs$qname[1], ])
print(table(pairs$read_number,pairs$passes))

# 65ga02b.2  Require every endpoint, quality and duplicate decision
# The HDF5 group sorts by start, span and decreasing alignment quality.
# A repeated position retains the highest-quality alignment in the
# stricter unique-fragment sensitivity only.
h5 <- reticulate::import("h5py",convert = FALSE)
f <- h5$File(control$h5,"r")
cached <- read_fragment_group(f,chromosome)
f$close()
same <- with(pairs,start0 == cached$start & isize == cached$length &
                       mapq == cached$mapq & first_at_position == cached$unique)
if (any(!same)) {
  i <- which(!same)[1]
  print(pairs[i, ])
  print(lapply(cached,function(x) x[i]))
  stop("Different fragment at row ",i)
}
stopifnot(nrow(pairs) == length(cached$start))
summary <- as.data.frame(table(read_number = pairs$read_number,
    passes_mapq = pairs$passes,first_at_position = pairs$first_at_position))
names(summary)[4] <- "fragments"
summary$track <- track
summary$chromosome <- chromosome
summary$minimum_mapq <- minimum_mapq
readr::write_tsv(summary,file.path(run_tables,"chr19_positive_lengths.tsv"))
cat(nrow(pairs),"paired fragments,",sum(pairs$passes),"at MAPQ",minimum_mapq,"or above.\n")
cat("Saved template orientation and duplication counts in",run_tables,"\n")
