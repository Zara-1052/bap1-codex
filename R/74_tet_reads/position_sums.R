# 74_tet_reads/position_sums.R
# Two complements to the fitted BigWigs, one with identical observed
# positions, one with common P7 strata but unequal measured positions.
source("74_tet_reads/channel_counts.R")
source("74_tet_reads/strand_baselines.R")

# One row summarizes all positions eligible in a group, chromosome,
# assay selection and support rule. Count negative signed H before
# truncation. An unobserved fitted track does not discard a raw site.
position_totals <- function(rows,raw,published) {
  i <- rows[raw$ok[rows]]
  rates <- raw$C[i, ,drop=FALSE]/raw$n[i, ,drop=FALSE]
  totals <- colSums(rates)
  labels <- if (ncol(rates)==6L) c("tk","wt1","wt2") else c("tk","comparator")
  extra <- numeric()
  for (j in seq_along(labels)) {
    m <- rates[,2L*j-1L]
    s <- rates[,2L*j]
    h <- s-m
    # Independent one-read binomial draws give a clipped value of 1
    # only if the BS base is C and the OxBS base is T.
    values <- c(projected=sum(pmax(0,h)),conflict=sum(h<0),one_each=sum(s*(1-m)))
    names(values) <- paste0(labels[j],"_",names(values))
    extra <- c(extra,values)
  }
  reference <- numeric()
  for (stage in names(published)) {
    ref <- published[[stage]]
    measured <- i[is.finite(ref$m[i])]
    values <- c(n=length(measured),h=sum(ref$h[measured]),m=sum(ref$m[measured]))
    names(values) <- paste0(stage,"_",names(values))
    reference <- c(reference,values)
  }
  c(n=length(i),totals,extra,reference)
}
# Count reads, retained Cs, summed P7 expectations and occupied
# strands separately in each cell. All six channels are tabulated
# on the same eligible reference grid before testing joint support.
stratum_totals <- function(rows,raw,ref) {
  use <- rows[!is.na(ref$state[rows])]
  cell <- ref$state[use]+1L
  result <- matrix(0,64L,1L+4L*length(pc_channels))
  result[,1] <- tabulate(cell,nbins=64L)
  columns <- c("P7_eligible",as.vector(outer(c("n","c","p","obs"),pc_channels,
                                    function(measure,label) paste(label,measure,sep="_"))))
  colnames(result) <- columns
  for (j in seq_along(pc_channels)) {
    weight <- raw$n[use,j]
    baseline <- if (j%%2L==1L) ref$m[use] else ref$s[use]
    if (!length(use)) next
    by_bin <- rowsum(cbind(weight,raw$C[use,j],weight*baseline,weight>0),cell,reorder=FALSE)
    result[as.integer(rownames(by_bin)),2:5+4L*(j-1L)] <- by_bin
  }
  result
}

# Repeat the same two questions for the remaining groups. Preserve
# zeros for empty groups and the original number of reference dyads
# so the effect of requiring the full panel can be inspected.
group_totals <- function(group,experiments,ref) {
  dyads <- group$index
  strands <- strand_rows(dyads)
  info <- list(group=group$group,window=group$window,reference=length(dyads))
  exact <- lapply(names(experiments),function(tag) {
    level <- if (tag=="strand6") "strand" else "dyad"
    index <- if (level=="strand") strands else dyads
    totals <- position_totals(index,experiments[[tag]],ref[[level]])
    data.frame(info,support=tag,as.list(totals),check.names=FALSE)
  })
  binned <- stratum_totals(strands,experiments$strand6,ref)
  list(position=dplyr::bind_rows(exact),bins=data.frame(info,stratum=0:63,binned))
}
