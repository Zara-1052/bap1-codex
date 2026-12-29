# 83_local_chemistry/paired_bands.R
# Compare two bands *of the same anchor*. All indices in R start at 1.
# A site can appear in multiple regions but a single region's arms
# are disjoint. The matching strata exclude the outcome libraries.
source("38_gene_contacts/sites.R")
source("81_joint_sites/selected_panel.R")
local_root <- "83_local_chemistry"
chemistry_tables <- file.path(local_root,"tables")
within_bands <- c("core","mid","outer")
band_pairs <- list(core_mid=c("core","mid"),core_outer=c("core","outer"),mid_outer=c("mid","outer"))
paired_chromosomes <- file.path(local_root,"pairs")
# Expand each left and right half-open arm to indices on the
# chromosome's sorted list of common CpGs. Edge counts are retained.
band_sites <- function(r,pos,zone) {
  loc <- dyad_index(pos,discord_arms(r,zone))
  from <- as.vector(t(loc$edges[,c(1L,3L)]))
  to <- as.vector(t(loc$edges[,c(2L,4L)]))
  n <- to-from
  row <- rep(seq_len(nrow(r)),each=2L)
  i <- rep(from,n)+sequence(n)
  region <- rep(row,n)
  stopifnot(all(tabulate(region,nrow(r))==loc$n),length(i)==length(region))
  list(row=region,site=i)
}
# Both sexes of one adult batch define bins. For the joint-age
# sensitivity the P12 suffix equals this control half, even for
# windows originally selected with the opposite early suffix.
match_quantities <- function(x,fold) {
  total <- 100*x$counts[, ,"T"]/x$depth
  hmc <- 100*x$counts[, ,"H"]/x$depth
  adult <- 9L+fold+c(0L,2L)
  early <- 1L+fold+c(0L,2L)
  test <- 10L-fold+c(0L,2L)
  stopifnot(!length(intersect(adult,test)))
  # Cap the closed 100% endpoint in the last category. The other
  # boundaries belong to the group starting at that percentage.
  bins <- function(y,pair,width) {
    average <- (y[,pair[1]]+y[,pair[2]])/2
    as.integer(pmin(floor(average/width),100/width-1))
  }
  t <- bins(total,adult,5)
  p <- bins(total,early,10)
  h <- bins(hmc,adult,5)
  strata <- list(all=integer(length(t)),adult=t,both=t*10L+p,typed=t*20L+h)
  measurements <- list()
  for (i in 1:2) {
    j <- test[i]
    measurements[[paste0("T",i-1L)]] <- total[,j+4L]-total[,j]
    measurements[[paste0("H",i-1L)]] <- hmc[,j+4L]-hmc[,j]
    measurements[[paste0("C",i-1L)]] <- total[,j]
    measurements[[paste0("CH",i-1L)]] <- hmc[,j]
  }
  list(strata=strata,measurements=do.call(cbind,measurements))
}
# Within each anchor and bin, assign both sides the smaller site
# count. A group without its partner gets no weight. Preserve the
# original summation order separately on each side.
shared_bins <- function(n,left,right,labels) {
  keys <- function(side) (side$row-1L)*100000L+labels[side$site]
  a <- keys(left)
  b <- keys(right)
  common <- sort(intersect(a,b),method="radix")
  i <- match(a,common)
  j <- match(b,common)
  count_a <- tabulate(i,length(common))
  count_b <- tabulate(j,length(common))
  mass <- pmin(count_a,count_b)
  keep <- function(side,cell,count) {
    selected <- which(!is.na(cell))
    group <- cell[selected]
    w <- mass[group]/count[group]
    pairs <- data.frame(row=side$row[selected],site=side$site[selected],
                 cell=labels[side$site[selected]],weight=w)
    amount <- numeric(n)
    if (nrow(pairs)) {
      by_row <- rowsum(w,pairs$row)
      amount[as.integer(rownames(by_row))] <- by_row[,1]
    }
    list(pairs=pairs,mass=amount)
  }
  x <- keep(left,i,count_a)
  y <- keep(right,j,count_b)
  stopifnot(max(abs(x$mass-y$mass))<1e-8,max(abs(x$mass-round(x$mass)))<1e-8)
  list(x=x$pairs,y=y$pairs,mass=x$mass)
}
# Unrepresented rows have zero mass. Their zero-filled totals must be
# excluded before the next analysis takes means.
weighted_band <- function(selection,values,mass) {
  result <- matrix(0,length(mass),ncol(values),dimnames=list(NULL,colnames(values)))
  if (nrow(selection)) {
    means <- rowsum(values[selection$site, ,drop=FALSE]*selection$weight,selection$row)
    at <- as.integer(rownames(means))
    result[at, ] <- means/mass[at]
  }
  result
}
# Ordered site identifiers and weights are large relative to the final
# matrix. Retain a digest per chromosome, pair, side and rule.
pair_signature <- function(x) {
  digest <- function(value) digest::digest(writeBin(value,raw(),size=if (is.integer(value)) 4L else 8L,
                                                    endian="little"),algo="sha256",serialize=FALSE)
  data.frame(n=nrow(x),sites=digest(as.integer(x$site-1L)),rows=digest(as.integer(x$row-1L)),
             cell=digest(as.integer(x$cell)),weight=digest(as.numeric(x$weight)))
}
