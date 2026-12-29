# 61_state_mixture/opposite_groups.R
# G/L encode normal CG gain/loss. B denotes two histone increases
# (H3K4me3 and RING1B). A denotes decreased H3K27ac.
opposing_groups <- function(panels,mode="main",code="11",distal=FALSE) {
  p <- panels[panels$mode==mode & panels$split==code,]
  labels <- c("GB","GA","LB","LA")
  names <- paste0(substr(labels,1,1),if (distal) "D" else "",
                  ifelse(substr(labels,2,2)=="B","_both","_acloss"))
  groups <- setNames(lapply(match(names,p$name),function(i) p$ordered_ids[[i]]+1L),labels)
  stopifnot(!length(intersect(c(groups$GB,groups$GA),c(groups$LB,groups$LA))))
  groups
}
separate_marks <- function(d) {
  list(GB=setdiff(d$GB,d$GA),GA=setdiff(d$GA,d$GB),LB=setdiff(d$LB,d$LA),LA=setdiff(d$LA,d$LB))
}

# Use a within-preparation ratio of unscaled group means. Drop each
# chromosome from both groups before recomputing the same contrast.
opposing_effect <- function(elements,raw,i,j) {
  ratio <- function(a,b) log2(colMeans(raw[a,,drop=FALSE])/colMeans(raw[b,,drop=FALSE]))
  response <- ratio(i,j)
  fit <- library_effect(response)
  omitted <- vapply(autosomes,function(chr) {
    y <- ratio(i[elements$chrom[i]!=chr],j[elements$chrom[j]!=chr])
    library_effect(y,exact=FALSE)$effect
  },0)
  list(summary=data.frame(n_a=length(i),n_b=length(j),fit,chromosome_interval(fit$effect,omitted)),
       response=response)
}

# Each normal state is compared with P63 on the same site groups. A
# measured zero remains visible. A complete log ratio then lacks support.
normal_direction <- function(a,b) {
  stopifnot(identical(names(a),names(b)),all(a>=0),all(b>=0),a["P63mat"]>0,b["P63mat"]>0)
  x <- a/a["P63mat"]
  y <- b/b["P63mat"]
  valid <- x>0 & y>0
  data.frame(state=names(a),a=a,b=b,a_vs_adult=x,b_vs_adult=y,positive_totals=valid,
    complete=ifelse(valid,log2(x/y),NA_real_),
    ten_percent=ifelse(valid,log2((.9+.1*x)/(.9+.1*y)),NA_real_),
    opposed=ifelse(valid,x<1 & y>1,NA),row.names=NULL)
}
direction_summary <- function(d) {
  earlier <- d[d$state %in% early_states,]
  stopifnot(nrow(earlier)==8L,all(earlier$positive_totals))
  opposed <- sum(earlier$opposed)
  stopifnot(opposed==sum(earlier$a_vs_adult<1 & earlier$b_vs_adult>1))
  data.frame(early_max_a=max(earlier$a_vs_adult),early_min_b=min(earlier$b_vs_adult),
    early_max=max(earlier$complete),early_min=min(earlier$complete),
    single_max=max(d$complete[d$state %in% state_names]),n_earlier_opposed=opposed,n_all=nrow(d),
    broad_max=max(d$complete))
}

# For a normal control with a minimum mature contribution and at most
# 2% earlier granule signal, enumerate the possible extremal ratios.
dominant_limit <- function(a,b,floor) {
  if (min(a,b)<=0) return(NA_real_)
  vertices <- expand.grid(adult=c("P63mat",other_states),early=early_states,younger=c(0,.02),
                          stringsAsFactors=FALSE)
  mean_signal <- function(v) floor*v["P63mat"]+vertices$younger*v[vertices$early]+
      (1-floor-vertices$younger)*v[vertices$adult]
  denominator <- min(mean_signal(a)/mean_signal(b))
  log2(max(a[state_names]/b[state_names])/denominator)
}
