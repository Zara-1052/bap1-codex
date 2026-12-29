# 19_long_genes/section_19c_external_tracks.R
# What signal spans each M10 gene in the independent granule-cell experiment?
# Unit    One gene and six external BigWigs (five H3K27ac and one Brd4)
# Inputs  19a genes, nuclear external track manifest and local GSE339012 files
# Outputs 19_long_genes/tables/external_signal.tsv.gz and external_coverage.tsv.gz
# From research/R in mariner_env run   Rscript 19_long_genes/section_19c_external_tracks.R

source("shared/formats.R")
source("19_long_genes/regions.R")
out <- "19_long_genes/tables"
nuclear <- Sys.getenv("RNA_NUCLEAR_TABLES","37_nuclear/tables")
tracks <- "/data2/codex/work/downloads/nuclear"
files <- read_long(file.path(nuclear,"external_marks.tsv"))
genes <- read_long(file.path(out,"genes.tsv.gz"))
labels <- c(d4 = "H3K27ac_IVEd4_ctrl",d8 = "H3K27ac_IVEd8_ctrl",d14 = "H3K27ac_IVEd14_ctrl",
            etv = "H3K27ac_IVEd8_etv1-sg1-2",brd = "H3K27ac_IVEd8_brd4-sg1-2",wt_brd = "P22_Brd4_WT")
fai <- read.delim("/data2/codex/work/reference_data/mm10.fa.fai",header = FALSE)
sizes <- setNames(fai[[2]],fai[[1]])
bw <- reticulate::import("pyBigWig",convert = FALSE)
np <- reticulate::import("numpy",convert = FALSE)

# 19c.1  Integrate stored runs over the entire gene instead of interior tiles
# Only represented bases contribute to a BigWig mean. Read full-resolution
# runs, trim the first and last to the queried interval, and sum in double
# precision. An explicit zero remains in the denominator.
gene_signal <- function(track,chr,start,end) {
  intervals <- track$intervals(chr,as.integer(start),as.integer(end))
  if (is.null(intervals) || inherits(intervals,"python.builtin.NoneType")) {
    stop("Missing coverage ",chr," ",start)
  }
  x <- reticulate::py_to_r(np$asarray(intervals,dtype = "float64"))
  width <- pmin(end,x[,2])-pmax(start,x[,1])
  covered <- sum(width)
  stopifnot(all(width > 0),covered <= end-start)
  c(mean = sum(x[,3]*width)/covered,covered = covered)
}
measure_track <- function(label) {
  name <- paste0("GSE339012_",labels[[label]],".bigwig")
  path <- file.path(tracks,name)
  digest <- digest::digest(file = path,algo = "sha256")
  stopifnot(digest == files$sha256[match(name,files$file)])
  track <- bw$open(path)
  on.exit(track$close())
  lengths <- unlist(reticulate::py_to_r(track$chroms()))
  stopifnot(all(lengths[autosomes] == sizes[autosomes]))
  values <- vapply(seq_len(nrow(genes)),function(i) {
    gene_signal(track,genes$chrom[i],genes$start[i],genes$end[i])
  },c(mean = 0,covered = 0))
  stopifnot(all(is.finite(values)),all(values["mean", ] >= 0))
  cat(label,name,digest,"\n")
  print(quantile(values["mean", ]))
  values
}

# 19c.2  Retain the full denominators for each sensitivity
# These signals retain bases under the lab masks. The lab and external
# experiments differ in age, tissue preparation and coverage.
first <- measure_track("d4")
print(data.frame(head(genes[c("name","length")]),head(t(first))))
values <- c(list(d4 = first),lapply(setNames(names(labels)[-1],names(labels)[-1]),measure_track))
signal <- data.frame(gid = genes$gid,lapply(values,function(x) x["mean", ]))
coverage <- data.frame(gid = genes$gid,width = genes$length,lapply(values,function(x) x["covered", ]))
write_long(signal,file.path(out,"external_signal.tsv.gz"),digits = 10L)
write_long(coverage,file.path(out,"external_coverage.tsv.gz"))
