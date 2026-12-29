# 63_chromatin_identity/track_calibration.R
# The RING1B calibration also applies to the other Polycomb factors,
# DNMT3A and both CTCF preparations. The remaining calibration pool
# includes GST-MeCP2 as well as the H2A.Z family.
factor_marks <- c("RING1B","RING1A","EZH2","SUZ12","JARID2","DNMT3A","CTCF_PCI","CTCF_NEB")
core_regions <- c("core","Ldist","prom","R")
marker_regions <- c("atoh1_in","atoh1_bg","ins_in","ins_bg")

# Match naming conventions across the normalized and BAM archives.
paired_label <- function(name) {
  value <- sub("^GST-MeCP2_","GST_",name)
  ring <- startsWith(name,"RING1B_")
  value[ring] <- sub("_adult_","_",value[ring])
  value
}
calibrate_tracks <- function(tracks,bams) {
  d <- tracks[tracks$role=="validation",]
  bam_label <- paired_label(d$library)
  index <- match(bam_label,bams$library)
  if (anyNA(index)) stop("Unmatched ",bam_label[which(is.na(index))[1L]])
  stopifnot(!anyDuplicated(bam_label),!anyDuplicated(bams$library))
  b <- bams[index,]
  units <- rowSums(d[paste0("bw_",core_regions)])
  raw <- rowSums(b[paste0("frag_",core_regions)])
  collapsed <- rowSums(b[paste0("col_",core_regions)])
  data.frame(library=d$library,bam_library=bam_label,mark=sub("_.*","",d$library),
    bw_units=units,bam_raw=raw,bam_col=collapsed,k_raw=units/raw,k_col=units/collapsed,
    bw_core_flankB=d$bw_core/(d$bw_Ldist+d$bw_R),bam_core_flankB=b$frag_core/(b$frag_Ldist+b$frag_R),
    bw_core_flankA=d$bw_core/(d$bw_Ldist+d$bw_prom+d$bw_R),
    bam_core_flankA=b$frag_core/(b$frag_Ldist+b$frag_prom+b$frag_R))
}
conversion_factors <- function(d) {
  ring <- d$mark=="RING1B"
  data.frame(k_raw=median(d$k_raw),k_pc=median(d$k_col[ring]),k_hist=median(d$k_col[!ring]))
}

# Convert and round *each region* separately, then combine the flanks.
# Keep the marker integrals on their native track scale.
effective_fragments <- function(tracks,libraries,factors) {
  x <- tracks[tracks$role=="primary",]
  metadata <- subset(libraries,source=="bigwig")
  y <- metadata[match(x$library,metadata$library),]
  stopifnot(identical(x$path,y$path))
  k <- ifelse(y$mark %in% factor_marks,factors$k_pc,factors$k_hist)
  records <- data.frame(y[c("library","mark","stage","label","batch","rep","path")],
    count_source=sprintf("bigwig_units/%.2f (approx.)",k),conversion=k,sex_metric=x$bw_chrY_over_chr19)
  for (field in core_regions) {
    units <- x[[paste0("bw_",field)]]
    records[[field]] <- as.integer(round(units/k))
    records[[paste0("raw_",field)]] <- as.integer(round(units/factors$k_raw))
  }
  for (field in marker_regions) records[[field]] <- x[[paste0("bw_",field)]]
  records$flank_A <- records$Ldist+records$prom+records$R
  records$flank_B <- records$Ldist+records$R
  records
}
