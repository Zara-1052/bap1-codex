# 44_valleys/cortical_comparisons.R
# One set of summit and chromosome definitions for the cortical DNA and
# chromatin comparisons. Preserve eligibility counts before and after coverage.
source("44_valleys/segment_fate.R")

# Keep the exact paired definitions of control groups and reference classes.
cortical_populations <- function(sites,assignments,early,late) {
  f <- assignments[assignments$early==early & assignments$late==late & assignments$cut==30, ]
  stopifnot(all(f$row==sites$row),all(f$center==sites$center),all(f$panel==sites$panel))
  first <- f$state %in% c("no_remnant","retained_part")
  states <- list(all=rep(TRUE,nrow(f)),early_only=first,other_than_early_only=!first,
      no_remnant=f$state=="no_remnant",retained_part=f$state=="retained_part",
      both=f$state=="both",outside=f$state=="outside")
  groups <- fate_cohorts(sites)[c("R_gain","R_below","Ub_R_gain","Ub_R_below",
                                 "inactive_both","inactive_ub","active_both","active_ub")]
  index <- list()
  for (panel in c("ub","ring")) for (group in names(groups)) {
    cohort <- which(sites$panel==panel & groups[[group]])
    for (state in names(states)) {
      rows <- cohort[states[[state]][cohort]]
      index[[paste(panel,group,state)]] <- rows
    }
  }
  index
}

# For one genomic window and support rule, compare matched measurements
# within control splits. Report the selected sites even for failed groups.
split_contrasts <- function(frame,ok,chrom,sets) {
  y <- as.matrix(frame)
  stopifnot(all(is.finite(y[ok, ])))
  means <- list()
  support <- lapply(sets,function(i) {
    keep <- i[ok[i]]
    c(total=length(i),kept=length(keep),chromosomes=length(unique(chrom[keep])))
  })
  for (key in names(sets)) {
    n <- support[[key]]
    if (n["kept"]<10 || n["chromosomes"]<3) next
    i <- sets[[key]]
    selected <- i[ok[i]]
    means[[key]] <- omit_chromosome(chrom[selected],y[selected,,drop=FALSE])
  }

  # Compare against a below-cutoff or activity reference, and also
  # against all other states of the same group for early-only sites.
  pairs <- data.frame(first=c("R_gain","Ub_R_gain","inactive_both","active_both","active_both","active_ub"),
    second=c("R_below","Ub_R_below","inactive_ub","active_ub","inactive_both","inactive_ub"))
  diffs <- list()
  for (key in names(means)) {
    parts <- strsplit(key," ",fixed=TRUE)[[1]]
    n <- support[[key]]
    diffs[[paste(key,"group")]] <- list(value=means[[key]],n=c(n,ref=0))
    for (other in pairs$second[pairs$first==parts[2]]) {
      ref <- paste(parts[1],other,parts[3])
      if (is.null(means[[ref]])) next
      diffs[[paste(key,"comparison",other)]] <- list(value=means[[key]]-means[[ref]],
                                 n=c(n,ref=unname(support[[ref]]["kept"])))
    }
    if (parts[3]=="early_only") {
      ref <- paste(parts[1],parts[2],"other_than_early_only")
      if (!is.null(means[[ref]]))
        diffs[[paste(key,"within other_than_early_only")]] <- list(value=means[[key]]-means[[ref]],
                                   n=c(n,ref=unname(support[[ref]]["kept"])))
    }
  }
  list(diffs=diffs,support=do.call(rbind,support))
}

# Combine only comparisons supported in all four control assignments.
# Average the split estimates within each omission before computing SE.
summarize_cortical <- function(results,support,window) {
  available <- Reduce(intersect,lapply(results,function(x) names(x$diffs)))
  rows <- lapply(available,function(key) {
    terms <- strsplit(key," ",fixed=TRUE)[[1]]
    values <- lapply(results,function(x) x$diffs[[key]]$value)
    counts <- do.call(rbind,lapply(results,function(x) x$diffs[[key]]$n))
    data.frame(support,window,panel=terms[1],group=terms[2],state=terms[3],category=terms[4],
      reference=if (length(terms)==5L) terms[5] else "",n_initial=mean(counts[,"total"]),
      n_min=min(counts[,"kept"]),n_max=max(counts[,"kept"]),n_ref_min=min(counts[,"ref"]),
      n_ref_max=max(counts[,"ref"]),fold_interval(values),row.names=NULL)
  })
  dplyr::bind_rows(rows)
}
cortical_support <- function(results,label,window) {
  dplyr::bind_rows(lapply(seq_along(results),function(j) {
    v <- results[[j]]$support
    data.frame(label,window,early=(j-1L)%/%2L+1L,late=(j-1L)%%2+1L,
      population=rownames(v),v,included=v[,"kept"]>=10 & v[,"chromosomes"]>=3,row.names=NULL)
  }))
}
