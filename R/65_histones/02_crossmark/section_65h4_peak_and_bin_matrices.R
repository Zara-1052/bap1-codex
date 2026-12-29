# 65_histones/02_crossmark/section_65h4_peak_and_bin_matrices.R
# How much of each library is recovered by each normalization reference?
# Unit    One autosomal peak, bin or midpoint class in one adult library.
# Inputs  65h control regions and bins, 65h2 samples, 65h3 counts.
# Outputs 65_histones/02_crossmark/tables/{q0,q15}.rds, library_sizes.tsv,
#         class_counts.tsv, boundary_changes.tsv, quiet_changes.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65h4_peak_and_bin_matrices.R

source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
peaks <- subset(read.delim(file.path(out,"regions.tsv.gz")),autosomal)
bins <- read.delim(file.path(out,"grid_15kb.tsv.gz"))
data.table::setDTthreads(1L)

# 1. Require one saved library in the exact metadata order. Keep
# duplicate spans, every candidate peak and all autosomal bins.
files <- file.path(out,"fragments",paste0(libraries$sample,".rds"))
samples <- lapply(files,readRDS)
stopifnot(identical(libraries$sample,vapply(samples,"[[","","sample")),
          identical(libraries$accession,vapply(samples,"[[","","accession")),
          !anyDuplicated(peaks$peak_id))

# 2. Bind each measurement by sample. The two histone references
# include peaks that were later filtered out of a laboratory analysis.
assemble <- function(quality) {
  selected <- lapply(samples,"[[",quality)
  counts <- function(field,rows=NULL) {
    x <- do.call(cbind,lapply(selected,"[[",field))
    colnames(x) <- libraries$sample
    if (!is.null(rows)) rownames(x) <- rows
    x
  }
  lab <- counts("lab",peaks$peak_id)
  bed <- counts("bed",peaks$peak_id)
  grid <- counts("bins")
  classes <- t(counts("classes"))
  stopifnot(nrow(grid)==nrow(bins),all(lab>=bed))
  totals <- vapply(selected,"[[",numeric(1),"total")
  share_inputs <- data.frame(libraries[c("sample","mark","genotype","date","sex")],
      run=libraries$accession,mapq=quality,total=totals,classes,
      in_inK27ac=colSums(lab[peaks$set=="inK27ac",]),
      in_inK27me3=colSums(lab[peaks$set=="inK27me3",]),
      quiet=colSums(grid[bins$quiet,]),quiet_bed=colSums(grid[bins$quiet_bed,]))
  saveRDS(list(lab=lab,bed=bed,bins=grid),file.path(out,paste0(quality,".rds")))

  # A changed observation is one peak in one library. A pair spanning
  # several peaks contributes to each and can enter several changes.
  edge <- do.call(rbind,lapply(unique(peaks$set),function(set) {
    change <- lab[peaks$set==set,]-bed[peaks$set==set,]
    data.frame(mapq=quality,set,sample=libraries$sample,
      peaks=nrow(change),changed=colSums(change!=0L),excess=colSums(change),max=apply(change,2,max))
  }))
  list(shares=share_inputs,changes=edge)
}
all_pairs <- assemble("q0")
high_quality <- assemble("q15")
classes <- rbind(all_pairs$shares,high_quality$shares)
changes <- rbind(all_pairs$changes,high_quality$changes)
print(aggregate(cbind(peaks,changed,excess)~mapq+set,changes,sum))
print(subset(classes,quiet_bed!=quiet,c(sample,mapq,quiet,quiet_bed)))
write_precise(changes,file.path(out,"boundary_changes.tsv"))
write_precise(classes,file.path(out,"class_counts.tsv"))
write_precise(subset(bins,quiet_bed!=quiet),file.path(out,"quiet_changes.tsv.gz"))

# 3. These columns correspond to the depth, background, and own-peak
# scale alternatives evaluated in the cross-mark models.
sizes <- libraries
sizes$frag_autosomal_all <- all_pairs$shares$total
sizes$frag_autosomal_q15 <- high_quality$shares$total
sizes$in_inK27ac_q15 <- high_quality$shares$in_inK27ac
sizes$in_inK27me3_q15 <- high_quality$shares$in_inK27me3
sizes$quiet <- high_quality$shares$quiet
sizes$quiet_bed <- high_quality$shares$quiet_bed
stopifnot(all(sizes$autosomes==sizes$frag_autosomal_all))
print(aggregate(cbind(frag_autosomal_all,frag_autosomal_q15,quiet)~mark,sizes,sum))
write_precise(sizes,file.path(out,"library_sizes.tsv"))
cat("Saved",nrow(peaks),"control peaks by",nrow(libraries),"libraries in",out,"\n")
