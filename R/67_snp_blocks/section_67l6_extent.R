# 67_snp_blocks/section_67l6_extent.R
# How much measured sequence is non-B6, and how well does a chosen donor explain it?
# Unit    A library for extent, an autosomal block for donor fit and allele summaries.
# Inputs  67h measured windows, 67g2 aggregated blocks and original four-digit block summaries.
# Outputs 67_snp_blocks/tables/{nonB6_extent_by_library,extent_summary,block_quantiles,donor_counts}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67l6_extent.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
measured <- readRDS(file.path(out,"library_windows.rds"))
blocks <- Sys.getenv("SNP_BLOCKS","67_snp_blocks/from_scores/blocks.tsv")
archive <- "../reviews/opus_audit/snp_blocks/results/blocks.tsv"
data.table::setDTthreads(1L)

# 1. Exclude chrX. Each scored window contributes one nominal Mb.
# Do not credit the gap between measured windows as an observation.
auto <- measured$keys$chrom!="chrX"
x <- measured$dose[auto,sort(libraries$lib,method="radix"),drop=FALSE]
j <- match(colnames(x),libraries$lib)
extent <- data.frame(lib=colnames(x),nonB6_mb=colSums(x>0,na.rm=TRUE),
  hom_mb=colSums(x==2L,na.rm=TRUE),measured_mb=colSums(!is.na(x)),
  depth=libraries$depth[j],assay=libraries$assay[j],row.names=NULL)
print(head(extent))
write_precise(extent,file.path(out,"nonB6_extent_by_library.tsv"))
group <- with(extent,ifelse(assay=="DevWT_H2AK119ub","DevWT",
                   ifelse(depth=="full","full-depth colony","subsampled colony")))
summary <- do.call(rbind,lapply(unique(group),function(class) {
  e <- extent[group==class,]
  data.frame(group=class,n=nrow(e),median_nonB6=median(e$nonB6_mb),min=min(e$nonB6_mb),
       max=max(e$nonB6_mb),median_hom=median(e$hom_mb),median_measured=median(e$measured_mb))
}))
print(summary)
write_precise(summary,file.path(out,"extent_summary.tsv"))

# 2. Block summaries use the Viterbi segmentation, before the
# measurement filter in 67h. Count donors once per block. Keep a
# two-strain label intact even if a constituent also occurs alone.
versions <- list(rounded_windows=read.delim(blocks),released_blocks=read.delim(archive))
donors <- details <- quantiles <- list()
for (version in names(versions)) {
  d <- subset(versions[[version]],chrom!="chrX")
  n <- unique(d$main_donor)
  frequency <- data.frame(version,donor=n,blocks=tabulate(match(d$main_donor,n),nbins=length(n)))
  donors[[version]] <- frequency[order(-frequency$blocks),]
  details[[version]] <- data.frame(version,blocks=nrow(d),libraries=length(unique(d$lib)),
    windows=median(d$n_windows),median_main_share=median(d$main_donor_read_share))

  # 3. Use one value per block with at least 500 donor-site reads.
  # The direct release preserves the original output precision. The
  # other path accumulates already rounded window fractions in 67g2.
  for (state in c("hom","het")) {
    b <- d[d$state==state & d$reads_donor_sites>=500,]
    p <- c(.1,.5,.9)
    quantiles[[paste(version,state)]] <- data.frame(version,state,blocks=nrow(b),prob=p,
      alt=quantile(b$alt_frac,p,na.rm=TRUE,names=FALSE),
      off=quantile(b$offdonor_alt_frac,p,na.rm=TRUE,names=FALSE))
  }
}
print(head(donors$rounded_windows,12))
print(do.call(rbind,details))
print(do.call(rbind,quantiles))
write_precise(do.call(rbind,details),file.path(out,"block_extent.tsv"))
write_precise(do.call(rbind,donors),file.path(out,"donor_counts.tsv"))
write_precise(do.call(rbind,quantiles),file.path(out,"block_quantiles.tsv"))
cat("Saved genome extent and donor comparisons in",out,"\n")
