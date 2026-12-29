# 48_inside_genes/section_48c2_control_centers.R
# Which H2AK119ub gain summits meet the active chromatin definition?
# Unit is a single mm10 base at the summit of a primary 48a window.
# Inputs are the 48a roster and the lab control K27ac and K27me3 BEDs.
# Outputs are tables/control_centers.tsv.gz and control_beds.tsv.
# Working directory is research/R on EC2.
# Rscript 48_inside_genes/section_48c2_control_centers.R

suppressPackageStartupMessages(library(dplyr))
source("shared/intervals.R")
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
directory <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),
                       "workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
beds <- c(ac="K27ac_ctrl.bed",me3="K27me3_ctrl.bed")
example <- "ub_4979"
roster <- readRDS(file.path(tables,"four_genes.rds"))
data.table::setDTthreads(1L)

# 1. The primary screen happened before looking at DNA. Intersect the
# center alone with the two control peak sets. The alternative acetylation
# reference in 48d can classify a different number of the same centers.
points <- roster$main %>% transmute(landmark,chrom,center,start=center,end=center+1L)
stopifnot(!anyDuplicated(points$landmark),all(roster$main$start<=points$center),
          all(points$center<roster$main$end))
read_peaks <- function(file) {
  x <- data.table::fread(file.path(directory,file),header=FALSE,select=1:3,data.table=FALSE,
                         col.names=c("chrom","start","end"))
  stopifnot(all(x$start>=0L),all(x$end>x$start))
  x
}
acetylation <- read_peaks(beds[["ac"]])
trimethylation <- read_peaks(beds[["me3"]])
centers <- as_bed_ranges(points)
points$ac_hits <- GenomicRanges::countOverlaps(centers,as_bed_ranges(acetylation),ignore.strand=TRUE)
points$me3_hits <- GenomicRanges::countOverlaps(centers,as_bed_ranges(trimethylation),ignore.strand=TRUE)
print(filter(points,landmark==example))
print(count(points,ac_hits,me3_hits))

# 2. Keep the exact two inputs and every membership, including failed
# criteria, so the four-group analysis can start at this table on a laptop.
points <- mutate(points,active=ac_hits>0L & me3_hits==0L)
sources <- data.frame(mark=names(beds),file=unname(beds),rows=c(nrow(acetylation),nrow(trimethylation)),
    sha256=vapply(file.path(directory,beds),function(p) digest::digest(file=p,algo="sha256"),""),
    row.names=NULL)
data.table::fwrite(sources,file.path(tables,"control_beds.tsv"),sep="\t")
data.table::fwrite(points,file.path(tables,"control_centers.tsv.gz"),sep="\t")
cat(sum(points$active),"of",nrow(points),"centers passed. Saved both tables in",tables,"\n")
rejected <- filter(points,!active)
if (nrow(rejected)) {
  print(head(rejected))
  stop("The input roster no longer satisfies the active definition. Revisit 29l1 before 48d.")
}
