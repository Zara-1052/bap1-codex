# 29_polycomb/matched_signals.R
# Keep relative library signals and fixed-weight genomic intervals
# separate. Resample chromosomes only for the latter.
source("29_polycomb/site_matching.R")
outcome_fields <- c("Fold","Conc_ctrl","ub_c","ub_d","ac_c","ac_d","atac_c","atac_d","pc_c","pc_d",
  "rna_cov_change","rna_near_100_change","e_me3_d","e_me3_c","e_ac_d","e_ub_d","f_me3_c","f_me3_d","focal_d",
  "me3_c","me3_m","me3_d","me3_ld","me3_a_d","me3_b_d","me3_gain","me3_loss","epi_me3","epi_me3_mut",
  "historic_Fold","historic_gain","ring_c","ring_m","ring_d","ring_ld","n_ring_d","f_ring_d","ring_gain",
  "ring_loss","ring_touched","k36me2_c","k36me2_d","k36me3_c","k36me3_d","f_k36me2_d","f_k36me3_d",
  "k27me1_c","k27me1_d","k27me1_m","z_c","z_d","zac_c","zac_d","zub_c","zub_d","e_z_c","e_zac_c",
  "z_minus_ac","z_minus_zac","sum_c","sum_d","mc_d","hmc_d","share_d","n_sum_d","n_hmc_d","f_sum_d",
  "f_hmc_d","f_share_d","gst_d")

# This earlier analysis used random multinomial weights even for
# five chromosomes. Later event-rate code enumerates all ordered
# samples for such a small panel. Do not exchange these procedures.
location_draws <- function(chrom,b=2000L) {
  keys <- sort(unique(chrom),method="radix")
  n <- length(keys)
  generator <- reticulate::import("numpy",convert=FALSE)$random$default_rng(52013L)
  draws <- array_from_file(generator$multinomial(as.integer(n),rep(1/n,n),size=as.integer(b)))
  colnames(draws) <- keys
  stopifnot(all(rowSums(draws)==n))
  draws
}
# Available-case denominators are specific to each outcome. The same
# genomic draws apply to the two arms and to every feature in a contrast.
weighted_site_effects <- function(d,upper,lower,b=2000L,fields=outcome_fields,draws=NULL,pooled=FALSE) {
  # 29k13 averages across disjoint selections. A site may belong to
  # different arms across splits, unlike a single matched comparison.
  stopifnot(nrow(d)==length(upper),length(upper)==length(lower),pooled || all(upper*lower==0))
  if (is.null(draws)) draws <- location_draws(d$chrom,b)
  x <- as.matrix(d[,fields,with=FALSE])
  storage.mode(x) <- "double"
  present <- is.finite(x)
  x[!present] <- 0
  group_means <- function(w) {
    numerator <- rowsum(x*w,d$chrom,reorder=FALSE)[colnames(draws),,drop=FALSE]
    weight <- rowsum(present*w,d$chrom,reorder=FALSE)[colnames(draws),,drop=FALSE]
    expected <- colSums(numerator)/colSums(weight)
    resampled <- (draws%*%numerator)/(draws%*%weight)
    list(estimate=expected,draws=resampled,observed=colSums((w>0)*present))
  }
  hi <- group_means(upper)
  lo <- group_means(lower)
  interval <- apply(hi$draws-lo$draws,2L,quantile,probs=c(.025,.975),na.rm=TRUE,names=FALSE)
  data.table(feature=fields,high=hi$estimate,low=lo$estimate,difference=hi$estimate-lo$estimate,
     chr_lower=interval[1,],chr_upper=interval[2,],n_high=hi$observed,n_low=lo$observed)
}
# Only one response in this historical panel depends on the
# disputed antibodies. Its control mean changes after rescaling.
# Keep recorded estimates intact and compute both alternatives.
alternate_controls <- function() {
  selected <- readRDS(file.path(prediction_root,"matched_sites.rds"))
  columns <- c("exchange_rescaled","exclude_rescaled")
  for (key in columns) {
    x <- readRDS(file.path(prediction_root,paste0(key,"_fields.rds")))
    selected[,(key):=x$e_zac_c[match(landmark,x$landmark)]]
  }
  selected[,.(landmark,exchange_rescaled,exclude_rescaled)]
}
with_alternative_controls <- function(d,recalibrated) {
  x <- recalibrated[match(d$landmark,landmark)]
  stopifnot(identical(x$landmark,d$landmark))
  cbind(d,x[,!"landmark"])
}

# In each library measure weighted upper over lower signal. Subtract
# its paired control ratio on the log2 scale and use the paired t
# interval. The number of pairs is independent of the number of sites.
pair_effects <- function(upper,lower) {
  stopifnot(length(upper)==length(lower),length(upper)%%2L==0L,all(upper>0),all(lower>0))
  relative <- log2(upper/lower)
  n <- length(relative)%/%2L
  delta <- relative[seq_len(n)+n]-relative[seq_len(n)]
  estimate <- mean(delta)
  se <- sd(delta)/sqrt(n)
  bound <- qt(.975,n-1L)*se
  data.table(ratioD=estimate,ratio_se=se,ratio_low=estimate-bound,ratio_high=estimate+bound,
             positive=sum(delta>0),minimum=min(delta),maximum=max(delta))
}
# Load every available window in site order; only raw, untransformed
# signal enters the ratios. Flanks are the two 11–50 kb sides combined.
me3_library_signals <- function(d) {
  ids <- c(primary_tracks("me3","ctrl"),primary_tracks("me3","mut"))
  tables <- list()
  for (window in c("local","near","core","body")) {
    panel <- read_panel("ub",window)
    rows <- match(d$row,panel$row)
    stopifnot(!anyNA(rows))
    tables[[window]] <- as.matrix(panel[rows,ids])
  }
  regional <- flank_table(use="all",fields=ids)
  index <- match(d$landmark,regional$landmark)
  stopifnot(!anyNA(index))
  tables$flank <- as.matrix(regional[index,ids,with=FALSE])
  response <- rowMeans(log2(1+tables$local[,5:8]))-rowMeans(log2(1+tables$local[,1:4]))
  stopifnot(max(abs(response-d$me3_d))<1e-6)
  for (k in names(tables)) rownames(tables[[k]]) <- d$landmark
  tables
}
# Compare five direct ratios and the ratio of the focal to the
# flanking means in each library. Use the same selected sites throughout.
me3_readouts <- function(tables,ids,upper,lower) {
  summaries <- contributions <- contrasts <- list()
  for (window in names(tables)) {
    values <- tables[[window]][ids,,drop=FALSE]
    high <- as.vector(crossprod(upper,values))
    low <- as.vector(crossprod(lower,values))
    stopifnot(all(high>0 & low>0))
    n <- ncol(values)%/%2L
    contrasts[[window]] <- list(high=high,low=low)
    summaries[[window]] <- cbind(pair_effects(high,low),
         data.table(ctrl_high=mean(high[1:n]),mut_high=mean(high[n+1:n]),
                    ctrl_low=mean(low[1:n]),mut_low=mean(low[n+1:n])))
    contributions[[window]] <- data.table(track=colnames(values),upper=high,lower=low,log2contrast=log2(high/low))
  }
  local <- contrasts$local
  flank <- contrasts$flank
  summaries$local_over_flank <- pair_effects(local$high/flank$high,local$low/flank$low)
  list(ratios=rbindlist(summaries,idcol="window",fill=TRUE),samples=rbindlist(contributions,idcol="window"))
}
