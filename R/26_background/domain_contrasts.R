# 26_background/domain_contrasts.R
# Match a control H3K27me3-only domain to quiet bins in the same
# compartment and acetylation-distance stratum. Empty library cells
# remain visible even in the analyses that drop them from the means.

# Distance indices 0..8 refer to the 26j table. The earlier boundaries
# have a separate column (old_dist) because a bin at 5 kb can move.
distance_groups <- list(
  primary=c(NA,NA,"5-20","5-20","20-50","50-100","100-500","100-500",">500"),
  fine=c(NA,NA,"5-10","10-20","20-50","50-100","100-200","200-500",">500"),
  incl_lt5=c(NA,"5-20","5-20","5-20","20-50","50-100","100-500","100-500",">500"),
  coarse=c(NA,NA,"5-50","5-50","5-50","50-500","50-500","50-500",">500"),
  original=c("in_peak","0-5kb","5-20kb","5-20kb","20-100kb","20-100kb","100-500kb","100-500kb",">500kb"),
  split20=c("in_peak","0-5kb","5-20kb","5-20kb","20-50kb","50-100kb","100-500kb","100-500kb",">500kb"))

# Return one row per library by stratum. D and Q denote counts, the
# *_bins columns measure readable 50 bp territory shared across samples.
# The order of the input count matrix must be identical to both keys.
match_cells <- function(data,quintile="bins50",distance="primary",by_sign=FALSE,
                        exclude_gaps=FALSE,strict=FALSE,integer_sign=FALSE) {
  labels <- data$territory
  molecules <- data$counts
  stopifnot(identical(colnames(molecules),data$libraries$id),nrow(labels)==nrow(molecules))
  q <- if (quintile=="none") rep(1L,nrow(labels)) else labels[[quintile]]
  direction <- if (integer_sign) labels$integer_sign else labels$polarity
  if (by_sign) q[is.na(direction) | direction==0L] <- NA_integer_
  if (integer_sign && quintile %in% c("bins50","bins25","qt")) q[direction==0L] <- NA_integer_
  used <- labels$cls>0L
  if (exclude_gaps) used <- used & !labels$gap
  if (strict) used <- used & !labels$at_half
  total <- colSums(molecules[used,,drop=FALSE])
  assigned <- used & !is.na(q)
  assigned_total <- colSums(molecules[assigned,,drop=FALSE])
  if (distance=="old_dist") {
    ds <- c("in_peak","0-5kb","5-20kb","20-100kb","100-500kb",">500kb")[labels$old_dist+1L]
  } else ds <- distance_groups[[distance]][labels$db+1L]
  side <- if (by_sign) direction else rep(0L,nrow(labels))
  keep <- assigned & labels$cls %in% c(1L,6L,7L) & !is.na(ds)
  parts <- data.table(row=which(keep),q=q[keep],polarity=side[keep],dist=ds[keep])
  parts[,group:=.GRP,by=.(q,polarity,dist)]
  keys <- unique(parts[,.(group,q,polarity,dist)])
  stopifnot(all(keys$group==seq_len(nrow(keys))))
  # Tabulate both territories on the same keys. If no quiet bins exist,
  # keep that row with Q = 0 in every library and flag it in the next step.
  all <- cbind(bins=labels$bins,molecules)
  add <- function(classes) {
    take <- labels$cls[parts$row] %in% classes
    grouped <- rowsum(all[parts$row[take],,drop=FALSE],parts$group[take])
    result <- matrix(0L,nrow(keys),ncol(all))
    result[as.integer(rownames(grouped)),] <- grouped
    result
  }
  D <- add(1L)
  Q <- add(6:7)
  sizes <- nrow(keys)
  keys[,`:=`(domain_bins=D[,1L],quiet_bins=Q[,1L])]
  out <- keys[rep(seq_len(sizes),ncol(molecules))]
  out[,`:=`(D=as.vector(D[,-1L,drop=FALSE]),Q=as.vector(Q[,-1L,drop=FALSE]),
           id=rep(colnames(molecules),each=sizes),readable=rep(total,each=sizes),
           with_pc=rep(assigned_total,each=sizes))]
  out
}

# Pair on assay and collection date (or the recorded pair). The
# pseudocount is added within library before the average of logs.
# Dropping an empty cell omits just that library from the corresponding
# mean. A minimum count instead removes the entire stratum for an assay.
within_strata <- function(cells,metadata,pseudo=0,minimum=10L,omit_zeros=FALSE,
                          denominator="readable",log_method=log2) {
  selected <- merge(cells,metadata[,.(id,assay,unit,genotype)],by="id")
  stopifnot(nrow(selected)==nrow(metadata)*uniqueN(cells$group),!anyDuplicated(metadata$id))
  selected[,min_count:=min(D,Q),by=.(assay,group)]
  depth <- selected[[denominator]]
  selected[,`:=`(log_domain=log_method((D+pseudo)/depth),log_quiet=log_method((Q+pseudo)/depth))]
  if (omit_zeros) {
    selected[D==0L,log_domain:=NA_real_]
    selected[Q==0L,log_quiet:=NA_real_]
  }
  # Control molecules and control geometric mean shares are different
  # weights, especially on dates with unequal library depths.
  changes <- selected[, .(
      ctrl_D=mean(log_domain[genotype=="ctrl"],na.rm=TRUE),
      mut_D=mean(log_domain[genotype=="mut"],na.rm=TRUE),
      ctrl_Q=mean(log_quiet[genotype=="ctrl"],na.rm=TRUE),
      mut_Q=mean(log_quiet[genotype=="mut"],na.rm=TRUE),
      ctrl_count=sum(D[genotype=="ctrl"]),
      n_zero_D=sum(D==0L),n_zero_Q=sum(Q==0L)),
    by=.(assay,unit,q,dist,polarity,group,domain_bins,quiet_bins,min_count)]
  changes[,`:=`(domain_change=mut_D-ctrl_D,quiet_change=mut_Q-ctrl_Q)]
  changes[,difference:=domain_change-quiet_change]
  changes[,keep:=domain_bins>0L & quiet_bins>0L & min_count>=minimum & is.finite(difference)]
  changes
}

# Use A/B for outer pairs of quintiles. Under the sign comparison the
# central quintile contributes on whichever side its score occupies.
side_sets <- function(delta,by_sign=FALSE) {
  if (by_sign) list(A_sign=delta[polarity==1],B_sign=delta[polarity== -1],pooled_sign=delta)
  else list(A=delta[q>=4L],B=delta[q<=2L],pooled=delta)
}

# The ratio-of-sums alternative compares mutant domain share to the
# share predicted by applying each quiet ratio to its control domain.
estimate_grid <- function(delta,by_sign) {
  groups <- side_sets(delta,by_sign)
  rbindlist(lapply(names(groups),function(k) {
    d <- copy(groups[[k]])
    d[,available:=sum(domain_bins),by=.(assay,unit)]
    d[keep==TRUE,{
      expected <- 2^ctrl_D * 2^quiet_change
      domain_share <- 2^mut_D
      estimates <- c(weighted.mean(difference,domain_bins),
                     weighted.mean(difference,2^ctrl_D),
                     log2(sum(domain_share)/sum(expected)))
      list(weights=c("territory","ctrl_fragments","ctrl_fragments"),
           estimator=c("wmean","wmean","ratio_of_sums"),side=k,
           value=estimates,n_strata=.N,domain_bins_used=sum(domain_bins),
           domain_bins_in_side=available[1L])
    },by=.(assay,unit)]
  }))
}

# Preserve the four assay names and the position of the 260430 injection
# in the original series when comparing the two reports.
historical_units <- function(libraries,requested="half",all_marks=TRUE) {
  rows <- libraries[libraries$route %in% c("common",requested)]
  if (!all_marks) rows <- rows[assay!="me3_adult"]
  rows[,.(id,assay,unit=contrast,genotype)]
}
verified_units <- function(libraries) {
  libraries[route!="read1",.(id,assay=review_assay,unit=verifier_unit,genotype)]
}


# The verifier used the earlier distance and gap rules, explicit empty
# cells, and weights from summed raw counts as a second estimator.
recount <- function(data,units,pc,split_sign=FALSE,integer_sign=FALSE) {
  support <- match_cells(data,pc,"old_dist",by_sign=split_sign,exclude_gaps=TRUE,
                         integer_sign=integer_sign)
  changes <- within_strata(support,units,pseudo=.5,minimum=0L,denominator="with_pc")
  groups <- side_sets(changes,split_sign)
  result <- rbindlist(lapply(names(groups),function(k) {
    groups[[k]][keep==TRUE,.(quintiles=pc,weights=c("territory","ctrl_fragments"),
        side=sub("pooled","all",k),
        value=c(weighted.mean(difference,domain_bins),weighted.mean(difference,ctrl_count)),n_cells=.N),
        by=.(assay,unit)]
  }))
  list(contrasts=result,cells=changes)
}
