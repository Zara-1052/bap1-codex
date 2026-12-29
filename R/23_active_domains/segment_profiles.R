# 23_active_domains/segment_profiles.R
# Construct measured covariates independently of the H3K27me3 pair used
# for the outcome. Input counts and segment lengths are exact integers.

balance_terms <- c("log2_width","ac_ctrl","ac_change","ub_ctrl","k4_ctrl","me3_ctrl_adult_other",
                   "me3_ctrl_p12","frac_k4","frac_atac","frac_ac")
squares <- c("log2_width","ac_ctrl","ac_change","ub_ctrl","me3_ctrl_adult_other","me3_ctrl_p12")

# The original pairing is by number, with the collection date used for
# exclusions. No matched-mouse claim follows from the sample suffix.
paired_ids <- function(meta,p) {
  index <- which(meta$stage=="adult" & meta$assay=="H3K27me3" & meta$pair_id==p)
  m <- meta[index]
  stopifnot(nrow(m)==2L,uniqueN(m$date)==1L,setequal(m$genotype,c("ctrl","mut")))
  list(ctrl=m[genotype=="ctrl",library],mut=m[genotype=="mut",library],date=m$date[1L])
}
assay_ids <- function(meta,assay,stage,condition,exclude=character(),include=NULL) {
  take <- meta$stage==stage & meta$assay==assay & meta$genotype==condition & !meta$date %in% exclude
  if (!is.null(include)) take <- take & meta$date %in% include
  if (!any(take)) stop("No libraries for ",assay," ",stage," ",condition)
  meta$library[take]
}

# Give preparations equal weight. The offset is half a fragment at the
# median depth of the samples used for that measurement.
mean_cpm <- function(counts,depth,ids) {
  Reduce("+",lapply(ids,function(id)counts[,id]/depth[id]*1e6)) / length(ids)
}
segment_density <- function(counts,depth,ids,territory) {
  offset <- .5 / median(depth[ids]) * 1e6
  log2((mean_cpm(counts,depth,ids)+offset)/territory)
}
segment_shift <- function(counts,depth,mut,ctrl) {
  offset <- .5/median(depth[c(mut,ctrl)])*1e6
  log2((mean_cpm(counts,depth,mut)+offset)/(mean_cpm(counts,depth,ctrl)+offset))
}

# Build a separate design for each endpoint pair. The own-control
# measurement is for diagnostics only, except in the labeled sensitivity.
segment_covariates <- function(counts,depth,meta,segments,p,all_bins,held_out=TRUE) {
  pair <- paired_ids(meta,p)
  omit <- if (held_out) pair$date else character()
  ctrl <- function(assay)assay_ids(meta,assay,"adult","ctrl",omit)
  mut <- function(assay)assay_ids(meta,assay,"adult","mut",omit)
  territory <- segments$n_bins/all_bins*1e6
  density <- function(ids)segment_density(counts,depth,ids,territory)
  data.table(log2_width=log2(segments$n_bins*50),ac_ctrl=density(ctrl("H3K27ac")),
             ac_change=segment_shift(counts,depth,mut("H3K27ac"),ctrl("H3K27ac")),
             ub_ctrl=density(ctrl("H2AK119ub")),
             ub_change=segment_shift(counts,depth,mut("H2AK119ub"),ctrl("H2AK119ub")),
             k4_ctrl=density(ctrl("H3K4me3")),
             me3_ctrl_adult_other=density(assay_ids(meta,"H3K27me3","adult","ctrl",pair$date)),
             me3_ctrl_p12=density(assay_ids(meta,"H3K27me3","P12","ctrl")),
             frac_k4=segments$frac_k4,frac_atac=segments$frac_atac,frac_ac=segments$frac_ac,
             me3_ctrl_own_diag=density(pair$ctrl))
}

# Use a ratio of group sums, never an average of single-segment ratios.
share_response <- function(mut,ctrl,depth_m,depth_c,multiplier=1) {
  log2((sum(multiplier*mut)/depth_m)/(sum(multiplier*ctrl)/depth_c))
}
pair_response <- function(data,indices,multiplier=1) {
  share_response(data$mut[indices],data$ctrl[indices],data$depth_mut[1],data$depth_ctrl[1],multiplier)
}

# The cut point is the first observed value reaching the requested
# cumulative fraction of territory. An observation equal to a cut point
# enters the upper group, including ties at repeated boundaries.
territory_cutoffs <- function(value,bins,k) {
  index <- order(value)
  cumulative <- cumsum(bins[index])/sum(bins)
  value[index[findInterval((1:(k-1L))/k,cumulative,left.open=TRUE)+1L]]
}
effective_n <- function(mass) sum(mass)^2/sum(mass^2)
source("23_peak_coordinates/full_peak_definition.R")
read_pair <- function(p,historical=FALSE,all_adult=FALSE,folder=peak_result_dir("23_active_domains")) {
  path <- file.path(folder,"profiles",paste0("pair",p,if(all_adult)"_all_adult" else "",".rds"))
  x <- readRDS(path)
  setDT(x)
  if (historical) x[,me3_ctrl_p12:=me3_ctrl_p12_half]
  x
}
