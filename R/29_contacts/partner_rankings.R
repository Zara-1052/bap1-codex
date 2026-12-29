# 29_contacts/partner_rankings.R
# Physical bin and panel membership stay distinct. The same lab pair
# may appear once in the primary panel and once in the narrower panel.
source("29_contacts/contact_contrasts.R")
scopes <- c("training","holdout","all")
panels <- c("P7","ub")
score_fields <- c("me3_d","me3_a_d","me3_b_d","ac_d","ub_d","atac_d","k36me2_d","e_me3_d","ring_d")
channels <- c("oe","central","bg_same","bg_bait","bg_partner","coverage")
partner_sites <- function(scope_name="all") {
  x <- readRDS(file.path(p7_tables,"pif_sites.rds"))
  stopifnot(scope_name %in% scopes)
  if (scope_name!="all") x <- x[scope==scope_name]
  stopifnot(!any(x$chrom=="chr9"),!anyDuplicated(x,by=c("panel","key")))
  x[,site:=seq_len(.N)]
  x
}
# Order eligible partners by score within a physical promoter bin.
# Ties at just one extreme are resolved by genomic partner coordinate.
# A constant score, including any singleton, has no defined comparison.
rank_partners <- function(sites,field) {
  d <- sites[,.(cluster,site,partner,score=get(field))]
  stopifnot(!anyNA(d$score))
  setorder(d,cluster,score,partner)
  first <- d[!duplicated(cluster)]
  last <- d[!duplicated(cluster,fromLast=TRUE)]
  stopifnot(identical(first$cluster,last$cluster))
  data.table(cluster=first$cluster,low=first$site,high=last$site,
             low_score=first$score,high_score=last$score,keep=last$score>first$score)
}
# Copy one value per pair and library into the requested panel order.
# A physical key can appear twice in that order. Return dimensions
# site × channel × age × library, including zero O/E measurements.
contact_matrix <- function(sites,values,normalization) {
  x <- values[method==normalization]
  stopifnot(!anyDuplicated(x,by=c("key","age","sample")))
  result <- array(NA_real_,c(nrow(sites),length(channels),2L,6L),
                  dimnames=list(NULL,channels,age_levels,contact_samples))
  for (stage in age_levels) for (id in contact_samples) {
    samples <- x[age==stage & sample==id]
    index <- match(sites$key,samples$key)
    if (anyNA(index)) stop("Missing ",stage," ",id," for ",sites$key[which(is.na(index))[1]])
    result[,,stage,id] <- as.matrix(samples[index,..channels])
  }
  stopifnot(all(is.finite(result)))
  result
}
contact_measurements <- function() {
  rbindlist(lapply(c("training","holdout"),function(scope) {
    readRDS(file.path(p7_tables,paste0("pif_contacts_",scope,".rds")))
  }))
}
