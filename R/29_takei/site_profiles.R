# 29_takei/site_profiles.R
# Relate a fixed 4,001 bp H2AK119ub gain to one normal 200 kb image region.
source("29_sides/shared_contrasts.R")
source("29_takei/image_regions.R")
source("29_polycomb/event_rates.R")
local_features <- c("gc","lnref","lnwidth","lntss","protein_body","cgi","fraction","usable180","hidden")
local_context <- c(local_features,"pc_c","rna_cov_mean","atac_c","ub_c","ac_c")
local_reference <- c(local_context,"center_P7","center_P21","center_P21_ac","center_P21_k36",
                      "b7","b21","b21_ac","b21_K36")
local_joint <- c(local_reference,"Fold","ub_d","ac_d","atac_d","e_ac_c","e_ub_c","e_ac_d","e_ub_d","n_ac_d","n_ub_d")
local_targets <- c(common_targets,"focal_d")
site_fields <- list(minimal=local_features,context=local_context,normal=local_reference,joint=local_joint)
region_fields <- list(minimal=sequence_fields,context=baseline_fields,normal=normal_fields,
  joint=c(normal_fields,"ub_d","ac_d","atac_d","early_ub_c","early_ub_d","early_ac_c","early_ac_d"))
exposures <- c("Granule_H3K27me2","Granule_H3K27me3","Granule_pol_vs_speckle",
               "PminusG_H3K27me3","specific_H3K27me2","Granule_H4K20me3","Granule_H3K9me3")
region_images <- unlist(lapply(ensembles,function(x) paste(x,primary_channels,sep="_")))
events <- c("relative_new","cross","GT1")

# A single representative can have a different chromosome than the
# preceding row when sorted on activity. Restore the exact site order.
image_sites <- function(mode,population="single",add_contrasts=FALSE) {
  data <- readRDS(file.path(transfer,paste0("sites_",mode,".rds")))
  x <- data$all
  selected <- x[data$representative]
  stopifnot(!anyDuplicated(selected$bin_id),setequal(selected$bin_id,x$bin_id))
  result <- if (population=="single") selected else x
  if (add_contrasts) {
    # Compute the granule-specific and between-cell measurements once
    # per distinct atlas region. Repeated sites inherit that same score.
    extra <- image_contrasts(selected)
    result <- cbind(result,extra[match(result$bin_id,selected$bin_id)])
  }
  result
}
site_counts <- function(d,policy="map30") {
  y <- readRDS(file.path(transfer,"site_counts.rds"))[[policy]]
  index <- match(d$landmark,rownames(y))
  stopifnot(!anyNA(index),!anyDuplicated(index))
  y[index,,drop=FALSE]
}

# Choose upper and lower cut points on distinct regions. Include all
# exact ties, even when the two resulting groups differ in size.
outer_sites <- function(d,field) {
  score <- d[[field]]
  one <- !duplicated(d$bin_id)
  stopifnot(all(is.finite(score)),all(score==score[match(d$bin_id,d$bin_id)]))
  cut <- quantile(score[one],c(.25,.75),type=7,names=FALSE)
  stopifnot(cut[2L]>cut[1L])
  use <- score<=cut[1L] | score>=cut[2L]
  list(keep=use,case=score[use]>=cut[2L],low=cut[1L],high=cut[2L],bins=sum(one))
}

# A local match combines the smaller-scale chromatin, distance,
# expression and visibility variables. The spatial match also balances
# the other imaging signals while keeping the ranking variable out.
site_design <- function(d,field,rule) {
  if (rule=="unweighted") return(matrix(numeric(),nrow=nrow(d),ncol=0L))
  columns <- c("Fold","ub_c","ub_d","ac_c","ac_d","n_ac_c","n_ac_d","n_ub_c","n_ub_d",
           "atac_c","lntss","lnref","protein_body","gc","fraction","usable180","hidden","pc_c","rna_cov_mean")
  x <- as.data.frame(d)[columns]
  x[] <- lapply(x,as.numeric)
  for (term in c("ub_c","ub_d","ac_c","ac_d","atac_c","lnref","gc","fraction","pc_c"))
    x[[paste0(term,"_sq")]] <- x[[term]]^2
  if (rule=="spatial") for (mark in primary_channels) {
    if (field=="Granule_pol_vs_speckle" && mark %in% c("RNAPIISer5-P","SF3A66")) next
    signal <- paste0("Granule_",mark)
    if (field=="PminusG_H3K27me3" && mark=="H3K27me3") {
      x$common_K27 <- d$Granule_H3K27me3+d$Purkinje_H3K27me3
    } else if (field=="specific_H3K27me2" && mark=="H3K27me2") {
      x$common_K27 <- d$rest_H3K27me2
    } else if (field!=signal) x[[mark]] <- d[[signal]]
  }
  names <- sort(unique(d$chrom),method="radix")[-1L]
  dummy <- 1*outer(d$chrom,names,"==")
  colnames(dummy) <- names
  cbind(as.matrix(x),dummy)
}
