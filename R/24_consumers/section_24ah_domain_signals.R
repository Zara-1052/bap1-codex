# 24_consumers/section_24ah_domain_signals.R
# Do the reference BigWigs recover the domain signals in the July export?
# Unit is a TAD span or a pair of 10 kb anchors on the mm10 assembly.
# Inputs are the two original domain tables and six reference BigWigs.
# Outputs are tables/domain_recount.tsv.gz and v3_q2_spotcheck.tsv.
# Working directory is research/R
# Rscript 24_consumers/section_24ah_domain_signals.R

library(data.table)
setDTthreads(1L)
source("24_consumers/interval_signals.R")
paper <- "/data2/rs_256/hic/cool/paper"
tracks <- "/data2/rs_256/hic/ref_bigwigs"
out <- "24_consumers/tables"
source_file <- file.path(paper,"Figure1_domain_remodeling/results/f1_tad_pc1.csv")
anchors <- fread(file.path(paper,"reference/tads/TAD_master_autosomes.tsv"),
                 select=c("TAD_name","anchor1_chr","anchor1_start","anchor1_end","anchor2_chr",
                          "anchor2_start","anchor2_end"))
parser <- reticulate::import("pandas",convert=FALSE)
domains <- as.data.table(reticulate::py_to_r(parser$read_csv(source_file)))
files <- c(K119ub="H2AK119ub",K27ac="H3K27ac",K27me3="H3K27me3")
stopifnot(!anyDuplicated(domains$TAD_name),!anyDuplicated(anchors$TAD_name))

# 24ah.1  Define interior and boundary intervals from the original anchors ----
ordered <- anchors[domains[,.(TAD_name)],on="TAD_name"]
stopifnot(all(ordered$anchor1_chr==ordered$anchor2_chr),
          all(ordered$anchor1_end<ordered$anchor2_start))
locations <- rbindlist(list(
  span=ordered[,.(TAD_name,chrom=anchor1_chr,start=anchor1_end,end=anchor2_start)],
  left=ordered[,.(TAD_name,chrom=anchor1_chr,start=anchor1_start,end=anchor1_end)],
  right=ordered[,.(TAD_name,chrom=anchor2_chr,start=anchor2_start,end=anchor2_end)]),idcol="scope")
print(locations[TAD_name==ordered$TAD_name[1L]])

# 24ah.2  Integrate each run at its exact overlap width ----
# The reference table reports sums, so do not divide by the domain
# width. A boundary value is the sum over both flanking anchors.
signals <- domains[,.(TAD_name,seqnames,start,end)]
for (mark in names(files)) {
  for (gt in c("Ctrl","Mut")) {
    path <- file.path(tracks,paste0(files[[mark]],gt,".bw"))
    area <- numeric(nrow(locations))
    for (chr in unique(locations$chrom)) {
      rows <- which(locations$chrom==chr)
      area[rows] <- region_signals(path,locations[rows])$area
    }
    span <- area[locations$scope=="span"]
    boundary <- area[locations$scope=="left"]+area[locations$scope=="right"]
    signals[,(paste(mark,"span",tolower(gt),sep="_")):=span]
    signals[,(paste(mark,"anchor",tolower(gt),sep="_")):=boundary]
    cat(mark,gt,length(span),"TADs measured\n")
  }
  for (key in paste(mark,c("span","anchor"),sep="_")) {
    signals[,(paste0(key,"_delta")):=get(paste0(key,"_mut"))-get(paste0(key,"_ctrl"))]
  }
}
write_precise(signals,file.path(out,"domain_recount.tsv.gz"))

# 24ah.3  Recreate the original 60-domain random sample ----
# Draw entire rows without replacement in the same July table order.
# NumPy supplies the PCG64 primitive. The comparison uses all rows above.
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(20261219L)
chosen <- 1L+as.integer(reticulate::py_to_r(rng$choice(as.integer(nrow(ordered)),60L,replace=FALSE)))
stopifnot(!anyDuplicated(chosen))
audit <- data.table(TAD=domains$TAD_name[chosen],file_ctrl=domains$K119ub_span_ctrl[chosen],
  bw_ctrl=signals$K119ub_span_ctrl[chosen],file_mut=domains$K119ub_span_mut[chosen],
  bw_mut=signals$K119ub_span_mut[chosen])
audit[,rel_ctrl:=abs(bw_ctrl-file_ctrl)/pmax(1,abs(file_ctrl))]
audit[,rel_mut:=abs(bw_mut-file_mut)/pmax(1,abs(file_mut))]
print(audit[order(-rel_ctrl)][1:4])
write_precise(audit,file.path(out,"v3_q2_spotcheck.tsv"))
cat("Saved direct measurements and the 60-row draw in",out,"\n")

