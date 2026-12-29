# 29_position/position_profiles.R
# Keep the disjoint block and summit-flank definitions separate
# until a library has supplied both a high and a low measurement.
source("29_sides/position_shares.R")
source("29_coding/weighted_orientation.R")
position_root <- "29_position/tables"
assay_root <- "29_marker_signals/tables"
position_stages <- c("initial","normal","all")
marker_set <- function(stage) c("me1","early","adult","ac",
                if (stage=="all") "ub",if (stage!="initial") "normal")
position_data <- function(stage) {
  stopifnot(stage %in% position_stages)
  file <- if (stage=="initial") "profiles_initial_map30.rds" else "extension/profiles_all_map30.rds"
  data <- readRDS(file.path(study_tables,file))
  keep <- c(marker_set(stage),"k36")
  data$signal <- data$signal[keep]
  data$logs <- data$logs[keep]
  data$samples <- data$samples[keep]
  stopifnot(!anyDuplicated(data$blocks$block),all(lengths(data$signal)>0L))
  data
}
# 'complete' uses the expanded per-library constraints.
# The unadjusted and genomic controls ignore any marker
# libraries except independent H3K36me2 measurements.
position_gene_weights <- function(stage,d) {
  base <- orientation_weights("initial")
  records <- list(sequence=list(rule="sequence",half="none",w=block_assignments(d,base)))
  if (stage=="all") {
    extra <- orientation_weights("all")
    direct <- fread(file.path(study_tables,"extension/within_adjusted_all_weights.tsv.gz"),dec=".")
    for (half in names(halves)) {
      w <- block_assignments(d,extra,"activity",half)
      records[[paste("activity",half)]] <- list(rule="activity",half=half,w=w)
      individual <- direct[balance=="library" & baseline==half]
      i <- match(individual$block,d$block)
      stopifnot(!anyNA(i),!anyDuplicated(i),length(i)>0,identical(individual$id,d$id[i]))
      w <- matrix(0,nrow(d),2L)
      w[i,] <- as.matrix(individual[,.(high,low)])
      stopifnot(max(abs(colSums(w)-1))<1e-9)
      records[[paste("complete",half)]] <- list(rule="complete",half=half,w=w)
    }
  }
  records
}
# One measurement per genomic unit. The averaging weight
# remains the same across samples. Empty pairs either contribute
# 50 percent or leave *all* samples of this assay together.
fixed_position <- function(stamp,units,s,arms,expected=NULL) {
  high <- arms[,1L,]
  low <- arms[,2L,]
  stopifnot(all(is.finite(arms)),min(arms)>=0,all(colSums(high)>0 & colSums(low)>0),
            min(units$mass)>0,abs(sum(units$mass)-1)<1e-8)
  ratio <- log2(colSums(high)/colSums(low))
  n <- length(ratio)%/%2L
  change <- mean(ratio[n+seq_len(n)]-ratio[seq_len(n)])
  if (!is.null(expected) && (length(expected)!=1L || abs(change-expected)>1e-8)) {
    print(stamp)
    stop("Pooled log ratio ",change," differs from earlier value ",paste(expected,collapse=","))
  }
  total <- high+low
  share <- high/total
  share[total<=0] <- .5
  share <- share*100
  stopifnot(all(share>=0 & share<=100))
  eligible <- rowSums(total<=0)==0L
  levels <- function(group) {
    center <- mean(group)
    half <- qt(.975,length(group)-1L)*sd(group)/sqrt(length(group))
    c(center-half,center+half)
  }
  records <- samples <- list()
  for (zero in c("half","observed")) {
    use <- if (zero=="half") rep(TRUE,nrow(units)) else eligible
    if (sum(use)<100L) stop("Low support for ",stamp$marker," in ",stamp$region)
    w <- units$mass[use]/sum(units$mass[use])
    chrom <- units$chrom[use]
    draws <- chromosome_draws(chrom)
    fit <- fraction_fit(share[use,],w,s,draws,chrom)
    if (zero=="half") primary <- fit
    a <- levels(fit$groups[[1L]])
    b <- levels(fit$groups[[2L]])
    tag <- cbind(stamp,zero=zero,n=sum(use),n_all=length(use),mass=sum(units$mass[use]),
                 effective=1/sum(w^2),libraries=nrow(s),prior_check=!is.null(expected),pooled_ratio_all=change)
    records[[zero]] <- cbind(tag,fit$row,level1_lo=a[1L],level1_hi=a[2L],level2_lo=b[1L],level2_hi=b[2L])
    samples[[zero]] <- cbind(s[,.(key,condition,sex,collection)],sample_fraction=fit$samples,
                           sample_ratio_all=ratio,tag)
  }
  list(primary=primary,effects=rbindlist(records),samples=rbindlist(samples),
       support=cbind(stamp,units[,.(id,chrom,mass)],eligible=eligible))
}
# Retain both age-specific comparisons and their interaction.
# The previously released age estimates used only the half
# rule, which preserves the full set of unit weights.
age_pairs <- function(results) {
  ages <- list()
  for (entry in results) {
    key <- entry$effects[1L,.(region,match,baseline,marker)]
    id <- paste(key$region,key$match,key$baseline)
    if (key$marker %in% c("early","adult")) {
      ages[[id]][[key$marker]] <- entry$primary
      ages[[id]]$key <- key[,.(region,match,baseline)]
    }
  }
  rbindlist(lapply(ages,function(fits)cbind(fits$key,age_difference(fits$early,fits$adult))))
}
