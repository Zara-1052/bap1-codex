# 63_chromatin_identity/section_63e_calibration.R
# Which effective fragment count is plausible when only a normalized track remains?
# Unit    One BigWig paired to its BAM, then one region on an unpaired track.
# Inputs  63a library identities, 63b track units and 63c read-one fragment counts.
# Outputs 63_chromatin_identity/tables/calibration*, conversion_factors.tsv and bigwig_calibrated.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63e_calibration.R

source("shared/precision.R")
source("63_chromatin_identity/track_calibration.R")
out <- "63_chromatin_identity/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
tracks <- read.delim(file.path(out,"bigwig_counts.tsv"))
bams <- read.delim(file.path(out,"bam_counts.tsv"))
data.table::setDTthreads(1L)

# 1. Compare the same four intervals in each paired preparation.
# Units per fragment can increase considerably after removing duplicates.
calibration <- calibrate_tracks(tracks,bams)
print(head(calibration))
describe <- function(x) c(n=length(x),mean=mean(x),sd=sd(x),min=min(x),q25=unname(quantile(x,.25)),
                           median=median(x),q75=unname(quantile(x,.75)),max=max(x))
distribution <- do.call(rbind,lapply(c("k_raw","k_col"),function(type) {
  groups <- split(calibration[[type]],calibration$mark)
  levels <- t(vapply(groups,describe,numeric(8L)))
  data.frame(type=type,mark=names(groups),levels,row.names=NULL)
}))
print(distribution)
print(describe(calibration$k_raw))
write_precise(calibration,file.path(out,"calibration.tsv"))
write_precise(distribution,file.path(out,"calibration_by_mark.tsv"))

# 2. The rank and median diagnostics compare track ratios with raw
# fragment ratios. A zero in either arm prevents a finite log2 difference.
relations <- lapply(c("flankB","flankA"),function(flank) {
  bw <- calibration[[paste0("bw_core_",flank)]]
  bam <- calibration[[paste0("bam_core_",flank)]]
  logratio <- log2(bw/bam)
  finite <- logratio[is.finite(logratio)]
  data.frame(flank=flank,n=length(bw),positive=length(finite),
    rho=cor(bw,bam,method="spearman"),median=median(finite),
    q25=quantile(finite,.25),q75=quantile(finite,.75),row.names=NULL)
})
ratios <- do.call(rbind,relations)
print(ratios)
write_precise(ratios,file.path(out,"calibration_ratios.tsv"))

# 3. Preserve the five-digit text read by the original genotype calculation.
# Test whether the rounding itself affects any converted count.
model_path <- file.path(out,"calibration_model.tsv")
write_precise(calibration,model_path,digits=5L)
factors <- conversion_factors(read.delim(model_path))
precise <- conversion_factors(calibration)
print(factors)
converted <- effective_fragments(tracks,libraries,factors)
alternative <- effective_fragments(tracks,libraries,precise)
fields <- c(core_regions,paste0("raw_",core_regions),"flank_A","flank_B")
changed <- converted[fields]!=alternative[fields]
print(colSums(changed))
print(subset(converted,batch=="260522",select=c(library,core,flank_A,flank_B)))
write_precise(factors,file.path(out,"conversion_factors.tsv"))
write_precise(converted,file.path(out,"bigwig_calibrated.tsv"))
write_precise(alternative,file.path(out,"bigwig_unrounded_calibration.tsv"))
cat(nrow(converted),"proxy-only libraries saved to",out,"\n")
