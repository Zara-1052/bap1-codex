# 29_polycomb/site_matching.R
# The reverse comparison groups sites by H3K27me3. The forward
# comparison groups by other marks and measures H3K27me3 afterward.
# Each balancing model observes only the columns named below.
source("29_polycomb/active_loci.R")
source("29_polycomb/overlap_weights.R")
source("29_polycomb/chromosome_draws.R")
match_root <- "29_polycomb/tables/matching"
response_sets <- list(raw=character(),ub=local_keys,ac=c(local_keys,acetyl_keys),
         loc=c(local_keys,acetyl_keys,site_keys),state=c(local_keys,acetyl_keys,site_keys,adult_keys),
         context=branch_inputs)
response_groups <- list(me3_d=names(response_sets),me3_a_d=c("raw","loc","state"),
                        me3_b_d=c("raw","loc","state"),focal_d=c("raw","loc","state"))
candidate_scores <- c("e_me3_d","e_me3_c","k36me2_d","k36me3_d","k27me1_c","k27me1_d","z_c","e_z_c",
   "z_minus_zac","zub_d","ring_d","ring_c","f_me3_d","pc_d","e_pc_d","sum_d","hmc_d",
   "sum_c","hmc_c","rna_cov_change","atac_d","f_ub_d","ac_m","ub_d")
extended_scores <- c("e_me3_d","k36me2_d","k36me3_d","ring_d","ring_c","f_me3_d",
                     "z_c","e_z_c","zub_d","k27me1_c","k27me1_d")
candidate_modes <- function(score) {
  modes <- c("raw","loc")
  if (score %in% extended_scores) {
    modes <- c(modes,"early","joint")
    if (score!="f_me3_d") modes <- c(modes,"region")
  }
  modes
}
# Main effects, their specified squares and interactions, then one
# indicator per chromosome after dropping the lexical first level.
site_covariates <- function(d,features) {
  if (!length(features)) return(matrix(numeric(),nrow=nrow(d),ncol=0L))
  x <- as.matrix(d[,features,with=FALSE])
  storage.mode(x) <- "double"
  square <- c("Fold","ub_c","ub_d","ac_c","ac_d","atac_c","e_me3_c","gc","lnref",
              "lntss","pc_c","pc_d","f_me3_d")
  columns <- intersect(square,features)
  if (length(columns)) {
    y <- x[,columns,drop=FALSE]^2
    colnames(y) <- paste0(columns,"_sq")
    x <- cbind(x,y)
  }
  interactions <- list(c("ub_c","ub_d"),c("ac_c","ac_d"),c("ub_d","ac_d"))
  for (pair in interactions) if (all(pair %in% features)) {
    product <- x[,pair[1L]]*x[,pair[2L]]
    x <- cbind(x,product)
    colnames(x)[ncol(x)] <- paste(pair,collapse="_by_")
  }
  other <- sort(unique(d$chrom),method="radix")[-1L]
  if (length(other)) x <- cbind(x,vapply(setNames(other,other),function(k) as.numeric(d$chrom==k),numeric(nrow(d))))
  stopifnot(!anyDuplicated(colnames(x)),all(is.finite(x)))
  x
}
response_covariates <- function(d,mode,grouping) {
  columns <- response_sets[[mode]]
  if (grouping %in% c("me3_a_d","me3_b_d") && mode %in% c("loc","state"))
    columns <- c(columns,sub("_d$","_c",grouping))
  site_covariates(d,columns)
}
candidate_covariates <- function(d,mode,score) {
  if (mode=="raw") return(site_covariates(d,character()))
  columns <- c(local_keys,acetyl_keys,site_keys)
  if (score=="ac_m") columns <- c(local_keys,site_keys)
  if (score=="ub_d") columns <- c("lnwidth","ub_c",acetyl_keys,site_keys)
  if (mode %in% c("early","joint","region")) columns <- c(columns,
     "e_ub_d","e_ac_d","e_ub_c","e_ac_c","pc_c","f_ac_c","f_ac_d","f_ub_d","f_ub_c")
  if (mode %in% c("joint","region")) columns <- c(columns,
     "e_me3_d","k36me2_d","pc_d","rna_cov_mean","rna_cov_change","atac_d","z_c","ring_c","k27me1_c")
  if (mode=="region") columns <- c(columns,"f_me3_d","f_me3_c")
  site_covariates(d,setdiff(unique(columns),score))
}
# Keep both tails inclusive. Never force a balance model on tied cutoffs.
outer_quarters <- function(d,field,forward=FALSE) {
  score <- d[[field]]
  bounds <- quantile(score,c(.25,.75),na.rm=TRUE,names=FALSE)
  # The forward code unpacked pandas quantiles to Python floats.
  # Comparing a binary32 score to that scalar rounds the boundary
  # back to binary32. The reverse code kept its NumPy double scalar.
  compare <- bounds
  if (forward && !field %in% c("pc_d","e_pc_d","rna_cov_change")) compare <- float32(bounds)
  high <- is.finite(score) & score>=compare[2L]
  low <- is.finite(score) & score<=compare[1L]
  if (any(high & low)) stop("Tied quartile boundaries at ",d$landmark[which(high & low)[1L]])
  chosen <- which(high | low)
  list(rows=chosen,d=d[chosen],high=high[chosen],n=sum(is.finite(score)),lower=bounds[1L],upper=bounds[2L])
}
# Use the same reference population for the training, untouched and
# combined calculations. Each split learns its own quartiles here.
matching_population <- function(use="all",subset="main") {
  d <- readRDS(file.path(prediction_root,"matched_sites.rds"))
  d <- d[chrom %in% chromosome_set(use)]
  switch(subset,main=d,distal=d[tss_dist>2000L & !cgi],promoter=d[tss_dist<=2000L],
         aclost=d[ac_loss==TRUE],external=d[ext_ac_P60==2L],stop("Unknown subset ",subset))
}
