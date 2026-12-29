# 56_mixtures/group_amounts.R
# The response contrast uses counts to weight classes and samples
# on common positions before averaging every included window equally.
source("56_mixtures/common_positions.R")
# Vary depth separately from weighting. Designs marked "shared"
# allow the two chromatin arms to overlap. A shared7 profile refers
# instead to requiring the identical CpG in the seven cell classes.
measurement_choices <- function(half,label) {
  common <- startsWith(label,"shared")
  units <- if (common) c("windows","dyads") else "windows"
  primary <- label %in% c("window12","shared12","window7","shared7")
  depth <- if (half=="all" && primary) c(1L,3L) else 1L
  rows <- list()
  for (n in depth) for (unit in units) {
    if (n==3L && unit=="dyads") next
    profile <- if (n==3L) paste0(label,"_three") else label
    extra <- (primary || label=="all_lab") && n==1L && unit=="windows" && half=="all"
    tests <- if (extra) restrictions else "all"
    for (restriction in tests) {
      designs <- if (restriction=="all") c("shared","separate") else "separate"
      rows[[length(rows)+1L]] <- data.frame(half,profile,unit,restriction,design=designs,minimum=n)
    }
  }
  dplyr::bind_rows(rows)
}
# Use weight one per window or one per contributing dyad. Preserve
# unoccupied chromosomes with zero numerator and zero denominator.
chromosome_amounts <- function(level,i,weight,chrom) {
  x <- level[i,,drop=FALSE]
  w <- weight[i]
  stopifnot(all(is.finite(x)),min(w)>0)
  a <- rowsum(cbind(weight=w,x*w),chrom[i],reorder=FALSE)
  by <- matrix(0,19,ncol(a),dimnames=list(autosomes,colnames(a)))
  by[rownames(a),] <- a
  direct <- colSums(x*w)/sum(w)
  stopifnot(max(abs(colSums(by)[-1]/sum(by[,1])-direct))<1e-8)
  by
}
select_amounts <- function(windows,grid,spec) {
  weight <- if (spec$unit=="windows") rep(1L,nrow(windows)) else grid$dyads
  eligible <- grid$eligible & grid$count>=spec$minimum
  rows <- measures <- list()
  for (screen in age_screens) {
    arms <- marker_membership(windows,screen,spec$restriction,spec$design)
    both <- rowSums(arms)==2L
    for (name in chromatin_arms) {
      candidates <- arms[,name]
      i <- which(candidates & eligible)
      key <- paste(screen,name)
      rows[[key]] <- data.frame(spec[mature_design],split=screen,arm=name,candidates=sum(candidates),
            retained=length(i),overlapped=sum(both[i]),n_dyads=sum(grid$dyads[i]),
            least_covered=sum(grid$count[i]),chromosomes=length(unique(windows$chrom[i])))
      measures[[key]] <- cbind(window=i,least=grid$count[i],dyads=grid$dyads[i],weight=weight[i])
    }
  }
  sizes <- dplyr::bind_rows(rows)
  if (min(sizes$retained)<50L) {
    excluded <- data.frame(spec[mature_design],min_windows=min(sizes$retained),reason="under 50 on one side")
    return(list(sizes=sizes,positions=measures,excluded=excluded))
  }
  sums <- lapply(measures,function(obs)
        chromosome_amounts(grid$level,obs[,"window"],weight,windows$chrom))
  table <- dplyr::bind_rows(lapply(names(sums),function(key) {
    tags <- sizes[match(key,names(sums)),c(mature_design,"split","arm")]
    data.frame(tags[rep(1,19),],chrom=autosomes,sums[[key]],row.names=NULL)
  }))
  list(sizes=sizes,positions=measures,sums=sums,table=table)
}
