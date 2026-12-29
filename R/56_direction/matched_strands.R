# 56_direction/matched_strands.R
# Compare true gain and loss measurements on the same sequence and
# similar measurements from a different animal. The comparison is
# repeated for every screen and, within screen, every chromosome deletion.
source("56_direction/paired_counts.R")
strand_values <- c("higher","lower","gap","mean","higher_depth","lower_depth",
                  "reference_T","reference_H","more","less","equal","A_difference","TM_difference","reference_plus")
support_fields <- c("eligible","in_matched","effective","mass","motifs","cells","n_higher","n_lower","n_equal")
strand_modes <- c("raw","motif","other10","other5","nano10","lab10","depth3","shared","other_onlyT")

# Reconstruct the integer He numerator before assigning a reference
# percentage to a bin. Ignore a missing percentage when n is zero.
he_reference <- function(panel) {
  n <- panel$depth
  count <- panel$he*n/100
  stopifnot(all(is.finite(count)==(n>0)),max(abs(round(count)-count),na.rm=TRUE)<.05)
  list(level=100*round(count)/n,depth=n)
}
# In each animal average the two strand rates for the reference.
# Technical replicates were combined by counts within each side in 56h.
nano_reference <- function(counts) {
  total <- nano_percent(counts,"T")
  hydroxy <- nano_percent(counts,"H")
  list(T=(total[,,1]+total[,,2])/2,H=(hydroxy[,,1]+hydroxy[,,2])/2)
}
# Divide after multiplying by 100. The equality tests here distinguish
# exact equal fractions from a directional difference.
paired_observations <- function(panel,stage,calls,mouse,he,nano) {
  name <- if (stage=="nano") paste0("CBM",mouse+1L) else dimnames(calls)[[2]][mouse]
  screens <- age_screens
  if (stage=="nano") {
    reads <- calls$n[,mouse,]
    y <- 100*calls$T[,mouse,]/reads
    ok <- panel$nano_main
    reference <- cbind(nano$T[,3L-mouse],nano$H[,3L-mouse])
    age <- "8w"
  } else {
    reads <- calls[,mouse,,"n"]
    y <- 100*calls[,mouse,,"m"]/reads
    ok <- pmin(reads[,1],reads[,2])>0
    if (stage=="pilot") {
      # Control 3139 pairs with mutant 3391, control 3200 with mutant
      # 3201. Their own batch cannot supply the reference or the screen.
      batch <- c(1L,2L,2L,1L)[mouse]
      stopifnot(name==pilot_ids[mouse])
      screens <- age_screens[substr(age_screens,2,2)==3L-batch]
      ids <- c(8,10)+3L-batch
      reference <- (panel$lab[,ids[1],c("T","H")]+panel$lab[,ids[2],c("T","H")])/2
      age <- "pilot"
    } else {
      partner <- c(2L,1L,4L,3L)[mouse]
      ids <- 2L*partner-c(1L,0L)
      reference <- he$level[,ids]
      ok <- ok & panel$exact & pmin(he$depth[,ids[1]],he$depth[,ids[2]])>=3L
      age <- if (mouse<=2L) "7w" else "79w"
    }
  }
  colnames(reference) <- c("reference_T","reference_H")
  stopifnot(all(is.finite(y[ok,])),all(is.finite(reference[ok,])))
  list(stage=stage,age=age,name=name,screens=screens,y=y,n=reads,ok=ok,reference=reference)
}

# The digit at a 5- or 10-point edge is assigned to the upper cell.
# Round in units of a bin and put exactly 100% in the final bin.
strand_bin <- function(value,bins) {
  stopifnot(all(is.finite(value)),min(value)>=0,max(value)<=100.00001)
  pmin(bins-1L,floor(round(value*bins/100,6)))
}
direction_observations <- function(sites,chosen,rule,profiles,panel) {
  direction <- rule$sign[sites]
  stopifnot(all(abs(direction)==1))
  flip <- direction<0
  p <- orient_matrix(chosen$y[sites,,drop=FALSE],flip)
  depth <- orient_matrix(chosen$n[sites,,drop=FALSE],flip)
  word <- if (rule$shift) panel$shift[sites] else panel$code[sites]
  at <- profiles[word+1L,,drop=FALSE]
  y <- cbind(higher=p[,1],lower=p[,2],gap=p[,1]-p[,2],mean=rowMeans(p),
     higher_depth=depth[,1],lower_depth=depth[,2],chosen$reference[sites,,drop=FALSE],
     more=p[,1]>p[,2],less=p[,1]<p[,2],equal=p[,1]==p[,2],
     A_difference=direction*at[,"A"],TM_difference=direction*at[,"TM"],reference_plus=!flip)
  stopifnot(identical(colnames(y),strand_values),all(is.finite(y)))
  list(sites=sites,word=word,y=y,flip=flip)
}
matched_cells <- function(data,mode,panel,average_nano,lab) {
  ids <- data$sites
  use <- rep(TRUE,length(ids))
  if (mode %in% c("nano10","shared")) use <- panel$nano_main[ids]
  if (mode=="depth3") use <- pmin(data$y[,"higher_depth"],data$y[,"lower_depth"])>=3
  code <- as.integer(data$word)
  if (!mode %in% c("raw","motif")) {
    reference <- switch(mode,nano10=average_nano[ids,],lab10=lab[ids,],
                         data$y[,c("reference_T","reference_H"),drop=FALSE])
    bins <- if (mode=="other5") 20L else 10L
    T <- strand_bin(reference[use,1],bins)
    H <- strand_bin(reference[use,2],bins)
    stratum <- if (mode=="other_onlyT") T else T*bins+H
    code[use] <- code[use]+4096L*stratum
  }
  stopifnot(all(code%%4096==data$word))
  list(use=use,key=as.integer(code))
}

# Retain both unweighted event counts and weighted event probabilities.
# The former count the sites that actually contribute a positive weight.
summarize_matched_cells <- function(data,chrom,key,loss,match_cells) {
  if (!length(loss)) return(NULL)
  unique_key <- sort(unique(key),method="radix")
  cell <- match(key,unique_key)
  K <- length(unique_key)
  id <- cell+K*as.integer(loss)
  contributions <- cbind(n=1,data)
  total <- matrix(0,2*K,ncol(contributions),dimnames=list(NULL,colnames(contributions)))
  counts <- rowsum(contributions,id,reorder=FALSE)
  total[as.integer(rownames(counts)),] <- counts
  # Form one total per match cell first. Missing cells have mass zero.
  # Subtract the chromosome sum before choosing the smaller arm size.
  blocks <- split(seq_along(chrom),factor(chrom,levels=1:19))
  values <- vector("list",20)
  for (drop in 0:19) {
    z <- total
    if (drop>0L && length(blocks[[drop]])) {
      take <- blocks[[drop]]
      delta <- rowsum(contributions[take,,drop=FALSE],id[take],reorder=FALSE)
      k <- as.integer(rownames(delta))
      z[k,] <- z[k,]-delta
    }
    n <- matrix(z[,1],K,2L)
    weight_sum <- if (match_cells) rep(pmin(n[,1],n[,2]),2) else as.vector(n)
    weights <- weight_sum/pmax(z[,1],1)
    available <- weight_sum>0
    if (!all(colSums(matrix(weight_sum,K,2))>0)) next
    one_arm <- function(arm) {
      index <- (arm-1L)*K+seq_len(K)
      ok <- available[index]
      j <- index[ok]
      mass <- sum(weight_sum[j])
      mean <- as.vector(crossprod(weights[j],z[j,-1,drop=FALSE]))/mass
      names(mean) <- strand_values
      counts <- colSums(z[j,c("more","less","equal"),drop=FALSE])
      stopifnot(sum(counts)==sum(z[j,1]),abs(sum(mean[c("more","less","equal")])-1)<1e-8,
                abs(mean["gap"]-mean["higher"]+mean["lower"])<1e-8)
      info <- c(eligible=sum(z[index,1]),in_matched=sum(z[j,1]),mass=mass,
          effective=mass^2/sum(weights[j]*weight_sum[j]),cells=sum(ok),
          motifs=length(unique(unique_key[ok]%%4096)))
      c(info,setNames(counts,c("n_higher","n_lower","n_equal")),mean)
    }
    arms <- rbind(gain=one_arm(1L),loss=one_arm(2L))
    fixed <- c("A_difference","TM_difference","reference_plus")
    if (match_cells) stopifnot(max(abs(arms[1,fixed]-arms[2,fixed]))<1e-9,arms[1,"mass"]==arms[2,"mass"])
    values[[drop+1L]] <- cbind(omit=drop,arms)
  }
  if (!any(lengths(values))) return(NULL)
  result <- do.call(rbind,values)
  data.frame(arm=rownames(result),result,row.names=NULL,check.names=FALSE)
}
