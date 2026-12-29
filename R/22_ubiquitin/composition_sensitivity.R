# 22_ubiquitin/composition_sensitivity.R
# Repeated sensitivity calculations for a common set of libraries.
distance_levels <- c("in_peak","0-0.5kb","0.5-1kb","1-2kb","2-5kb","5-10kb","10-20kb",
                     "20-50kb","50-100kb","100-200kb","200-500kb",">500kb")
tier_names <- c("no_gene","genic_unmatched","genic_filtered","genic_T1_low","genic_T2_mid","genic_T3_top")

# Invert the integer code in library_counts.R. This avoids any merge
# between different sets of overlapping elements.
decode_counts <- function(tab) {
  x <- copy(tab)
  x[, lab:=code%%8L]
  x[, ovl:=(code%/%8L)%%4L]
  x[, dac:=(code%/%32L)%%12L]
  x[, tierN:=(code%/%384L)%%6L]
  x[, tierT:=(code%/%2304L)%%6L]
  x[]
}

# Fill zero cells explicitly. A sample with no observations in a particular
# stratum must not change the order or denominator of other samples.
count_matrix <- function(tab,group,levels,ids=sort(unique(tab$srr))) {
  x <- matrix(0,nrow=length(ids),ncol=length(levels),dimnames=list(ids,levels))
  if (!nrow(tab)) return(x)
  row <- match(tab$srr,ids)
  col <- match(group,levels)
  stopifnot(!anyNA(row),!anyNA(col))
  combined <- row+(col-1L)*length(ids)
  total <- rowsum(matrix(tab$count,ncol=1L),combined,reorder=FALSE)
  x[as.integer(rownames(total))] <- total[,1L]
  x
}
class_shares <- function(tab,field="lab") {
  counts <- count_matrix(tab,class_names[tab[[field]]+1L],class_names)
  depth <- rowSums(counts[,1:7])
  shares <- counts[,1:7]/depth
  quiet <- shares[,"quiet_inter"]+shares[,"quiet_genic"]
  list(shares=cbind(shares,quiet=quiet,outside_peaks=quiet+shares[,"flank"]),depth=depth)
}

# The grouping unit is a collection date, including under the smaller
# alternate-index subset. Omit unmatched dates. Keep non-finite contrasts
# missing in the resulting table, as in the exploratory record.
date_shifts <- function(x,meta) {
  sample <- meta[match(rownames(x),meta$srr)]
  stopifnot(!anyNA(sample$date),!anyDuplicated(sample$srr))
  log_share <- log2(x)
  rbindlist(lapply(sort(unique(as.character(sample$date))),function(date) {
    ctrl <- sample$date == date & sample$genotype == "ctrl"
    mut <- sample$date == date & sample$genotype == "mut"
    if (!any(ctrl) || !any(mut)) return(NULL)
    effect <- colMeans(log_share[mut,,drop=FALSE],na.rm=TRUE) - colMeans(log_share[ctrl,,drop=FALSE],na.rm=TRUE)
    effect[!is.finite(effect)] <- NA_real_
    cbind(data.table(date=date,n_ctrl=sum(ctrl),n_mut=sum(mut)),as.data.table(as.list(effect)))
  }))
}
class_effects <- function(shares,meta) {
  z <- date_shifts(shares,meta)
  z[, me3_only_minus_quiet:=me3_only-quiet]
  z[, me3_only_minus_quiet_inter:=me3_only-quiet_inter]
  z[]
}
long_shifts <- function(tab,setting) {
  y <- melt(tab,id.vars=c("date","n_ctrl","n_mut"),variable.name="group",
            value.name="log2_mut_ctrl",variable.factor=FALSE)
  y[,setting:=setting]
  y
}
across_dates <- function(shifts,groups=c("setting","group")) {
  shifts[, {
    x <- log2_mut_ctrl[is.finite(log2_mut_ctrl)]
    list(mean_over_dates=if (length(x)) mean(x) else NA_real_,sd_over_dates=sd(x),
         min_date=if(length(x)) min(x) else NA_real_,max_date=if(length(x)) max(x) else NA_real_,
         n_dates=length(x),n_dates_negative=sum(x<0))
  },by=groups]
}
by_distance <- function(d,depth) {
  m <- count_matrix(d,distance_levels[d$dac+1L],distance_levels,names(depth))
  s <- m/depth
  s[s==0] <- NA_real_
  s
}

# Standardize one source class to a reference territory distribution, using
# only supported distance or distance × genic bins. Return the unmatched
# reference fraction to show what the weighted contrast cannot represent.
standardize_territory <- function(counts,area,source,reference,keys) {
  s <- area[source(area),.(source=sum(count)),by=keys]
  r <- area[reference(area),.(reference=sum(count)),by=keys]
  common <- merge(s,r,by=keys)[source>0 & reference>0]
  common[,weight:=reference/source]
  scaled <- merge(counts[source(counts)],common,by=keys,allow.cartesian=TRUE)
  observed <- merge(counts[reference(counts)],common,by=keys,allow.cartesian=TRUE)
  compare <- merge(scaled[,.(expected=sum(count*weight)),by=srr],
                   observed[,.(observed=sum(count)),by=srr],by="srr",all=TRUE)
  list(counts=compare,missing=1-sum(common$reference)/sum(r$reference),weights=common)
}
