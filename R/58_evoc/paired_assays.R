# 58_evoc/paired_assays.R
# Match the two adult assays by actual contributors and retain their
# depths separately. All arrays here use [site, pool, strand, (form)].
source("58_evoc/chemical_models.R")
paired_strands <- function() {
  panel <- evoc_panel()
  data <- strand_values(evoc_arrays())
  em <- em_panel()
  pools <- evoc_pools()
  bridge <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
  samples <- unique(bridge[c("sample","em_sample")])
  stopifnot(identical(panel,em$panel),nrow(bridge)==24L,!anyDuplicated(bridge$tag),
            nrow(samples)==8L,!anyDuplicated(samples$sample),!anyDuplicated(samples$em_sample),
            all(table(bridge$sample)==3L))
  adult <- pools$sample_id[pools$stage=="adult"]
  labels <- samples$em_sample[match(adult,samples$sample)]
  roster <- match(labels,em$samples)
  stopifnot(identical(roster,c(3L,4L,1L,2L,7L,8L,5L,6L)))
  depth <- aperm(data$depth,c(1,3,2))
  value <- aperm(simplify2array(data$percent,higher=TRUE),c(1,3,2,4))
  em_depth <- em$depth[,roster, ]
  em_value <- em$percent[,roster, ]
  dimnames(em_depth)[[2]] <- dimnames(em_value)[[2]] <- adult
  stopifnot(identical(dimnames(depth)[[2]],pools$sample_id),
            identical(dimnames(value)[[4]],evoc_forms))
  each <- pmin(depth[, ,1],depth[, ,2])
  common <- Reduce(pmin,as.data.frame(each))
  joint <- pmin(common,em$min_depth)
  list(panel=panel,pools=pools,samples=data.frame(adult,em=labels,row=roster),
       value=value,depth=depth,em=em_value,em_depth=em_depth,each=each,common=common,joint=joint,
       chrom=match(panel$chrom,autosomes),design=strand_design(panel))
}

# Favor the strand with a higher score in the designated model. For
# the unselected control, use the genomic plus strand even at ties.
side_definitions <- function(x) {
  a <- x[,"A"]
  tm <- x[,"TM"]
  shift <- x[,"shift_A"]
  select <- function(keep,score) list(keep=keep,reverse=score<0)
  list(strong=select(abs(a)>=2,a),
       aligned=select(abs(a)>=1 & sign(a)*tm>=.5,a),
       opposed=select(abs(a)>=1 & sign(a)*tm<= -.5,a),
       strong_TET=select(abs(tm)>=1,tm),
       shift=select(abs(shift)>=1 & sign(shift)*x[,"shift_TM"]>=.5,shift),
       all=select(rep(TRUE,nrow(x)),rep(1,nrow(x))))
}
# Return a site's order in the measured array and whether the second
# genomic strand becomes the first column. Reuse this order at every age.
oriented_sites <- function(group,definition,depth,minimum,chrom,start) {
  possible <- group & definition$keep
  index <- which(possible & depth>=minimum)
  reverse <- definition$reverse[index]
  ch <- chrom[index]
  n <- length(index)
  support <- data.frame(sites=n,windows=length(unique(ch*1e9+start[index])),eligible=sum(possible),
                         fewest_after_omit=n-max(tabulate(ch,19L)),forward=sum(!reverse))
  list(index=index,reverse=reverse,chrom=ch,support=support)
}
# Put the sequence-preferred side first without exchanging the age,
# sample or chemistry axes of the array.
prefer_side <- function(y,reverse) {
  shape <- dim(y)
  labels <- dimnames(y)
  stopifnot(shape[1]==length(reverse),shape[3]==2L,all(is.finite(y)))
  dim(y) <- c(shape[1:3],prod(shape[-(1:3)]))
  y[reverse, , , ] <- y[reverse, ,2:1, ,drop=FALSE]
  dim(y) <- shape
  labels[[3]] <- c("favored","other")
  dimnames(y) <- labels
  y
}

# Return a full sum followed by the 19 omissions. A chromosome with no
# sites contributes zero. The observations are in reference order.
omit_sums <- function(chrom,y) {
  y <- as.matrix(y)
  stopifnot(nrow(y)==length(chrom),!anyNA(chrom),all(is.finite(y)))
  partial <- rowsum(y,chrom,reorder=FALSE)
  block <- matrix(0,19L,ncol(y),dimnames=list(autosomes,colnames(y)))
  block[as.integer(rownames(partial)), ] <- partial
  jack_totals(block)
}
four_sides <- function(first,second) {
  cbind(favored=first,other=second,gap=first-second,mean=(first+second)/2)
}
normal_changes <- function(z) {
  early <- z[,2]-z[,1]
  adult <- z[,4]-z[,3]
  result <- cbind(z,early,adult,z[,3]-z[,1],z[,4]-z[,2],adult-early)
  colnames(result) <- development_terms
  result
}
# The adult assays are compared after imposing the same CpGs and the
# same preferred side, with one vote per CpG regardless of read count.
side_means <- function(data,job,sites,include_em=FALSE) {
  i <- sites$index
  y <- prefer_side(data$value[i,job$test, , ,drop=FALSE],sites$reverse)
  ch <- sites$chrom
  count <- omit_sums(ch,rep(1,length(i)))[,1]
  stopifnot(min(count)>0)
  per_side <- function(side) {
    change <- lapply(evoc_forms,function(k) normal_changes(omit_sums(ch,y[, ,side,k])/count))
    names(change) <- evoc_forms
    change$M_minus_halfT <- change$M-.5*change$T
    stopifnot(max(abs(change$T-change$M-change$H-change$untyped))<1e-8)
    if (include_em) {
      a <- prefer_side(data$em[i,job$test[3:4]-8L, ,drop=FALSE],sites$reverse)
      raw <- omit_sums(ch,a[, ,side])/count
      change$EM <- cbind(adult_ctrl=raw[,1],adult_mut=raw[,2],adult=raw[,2]-raw[,1])
      change$evoC_minus_EM <- change$T[,colnames(change$EM)]-change$EM
    }
    change
  }
  first <- per_side(1L)
  second <- per_side(2L)
  labels <- values <- list()
  for (chemical in names(first)) {
    a <- first[[chemical]]
    b <- second[[chemical]]
    labels[[chemical]] <- data.frame(effect=colnames(a),chemical)
    values[[chemical]] <- array(c(a,b,a-b,(a+b)/2),dim=c(20L,ncol(a),4L))
  }
  tags <- dplyr::bind_rows(labels)
  y <- array(NA_real_,c(20L,nrow(tags),4L),
       dimnames=list(c("full",autosomes),NULL,c("favored","other","gap","mean")))
  for (k in names(values)) y[,tags$chemical==k, ] <- values[[k]]
  list(tags=tags,values=y)
}
