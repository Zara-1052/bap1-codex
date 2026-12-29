# 68_response/response_pairs.R
# Direct comparisons do not condition on the fitted regressors.
# Classes require opposite signs at different CpGs in the same tile.
source("68_response/response_data.R")
pair_support <- c("base_tiles","base_dyads","high_available","low_available","high_used",
                  "low_used","cells","tiles","more","less")
pair_fields <- c("dA","dTM","ont_T","ont_H","orient_T","orient_H","orient_fail",
   "orient_other_T","screen_P12","screen_adult","ctrl_P12","ctrl_adult","mut_P12",
   "mut_adult","normal","adult","young","interaction","adult_H","adult_M")

# A positive oriented T means that the DNMT3A-favored side has
# more modification. Here the threshold uses the absolute score gap,
# without the RMS rescaling of the continuous regression predictor.
pair_measurements <- function(d,i,profile,key) {
  delta <- sequence_matrix(profile,d$words[i],"strand")
  sign <- sign(delta[,"A"])
  scores <- delta[,c("A","TM")]*sign
  lab <- laboratory_scores(d,i,key)
  rate <- function(name) rowMeans(lab$contrasts[,paste0(name,c("_F","_M"))])
  ctrl0 <- rate("total_P12_ctrl")
  ctrl1 <- rate("total_adult_ctrl")
  mut1 <- rate("total_adult_mut")
  normal <- rate("total_normal")
  late <- rate("total_adult")
  early <- rate("total_P12")
  interaction <- rate("total_interaction")
  stopifnot(max(abs(late-mut1+ctrl1))<1e-9)
  by_mouse <- lapply(mouse_ids,function(mouse) {
    z <- observed_strands(d$raw,i,mouse)
    list(level=100*(z$plus+z$minus)/2,gap=100*(z$plus-z$minus)*sign)
  })
  by_mouse[[3]] <- Map(function(x,y) (x+y)/2,by_mouse[[1]],by_mouse[[2]])
  out <- list()
  for (j in 1:3) {
    y <- by_mouse[[j]]
    other <- by_mouse[[c(2,1,3)[j]]]$gap[,"T"]
    values <- cbind(scores,y$level[,c("T","H")],y$gap[,c("T","H","failed")],other,
               100*lab$states[,c(1,3)],ctrl0,ctrl1,ctrl0+early,mut1,normal,late,early,interaction,
               rate("H_adult"),rate("M_adult"))
    colnames(values) <- pair_fields
    stopifnot(all(is.finite(values)))
    out[[c(mouse_ids,"mice")[j]]] <- values
  }
  out
}

# First average qualifying CpGs within each cell, then matched cells
# within each occupied tile. The T10 version requires the same decile
# of external T. Retain all denominators, including unsupported groups.
paired_windows <- function(region,z,spec) {
  high <- z[,"dA"]>=1 & z[,"orient_T"]>10+1e-9
  low <- z[,"dA"]>=1 & z[,"orient_T"]< -10-1e-9
  band <- pmin(9L,pmax(0L,floor(z[,"ont_T"]/10+1e-10)))
  label <- if (spec=="T10") 10*region+band else region
  cells <- sort(unique(label))
  id <- match(label,cells)
  nh <- tabulate(id[high],length(cells))
  nl <- tabulate(id[low],length(cells))
  usable <- nh>0 & nl>0
  sizes <- setNames(c(length(unique(region)),length(region),sum(high),sum(low),
           sum(nh[usable]),sum(nl[usable]),sum(usable),0,0,0),pair_support)
  keys <- as.vector(outer(pair_fields,c("aligned","opposite","difference"),function(f,k) paste(k,f,sep="_")))
  if (!any(usable)) return(c(sizes,setNames(numeric(length(keys)),keys)))
  tiles <- if (spec=="T10") cells[usable]%/%10 else cells[usable]
  width <- as.vector(rowsum(rep(1,length(tiles)),tiles,reorder=FALSE))
  high_low_mean <- function(selected,n) {
    sums <- grouped_totals(id[selected],z[selected,,drop=FALSE],length(cells))
    means <- sums[usable,,drop=FALSE]/n[usable]
    rowsum(means,tiles,reorder=FALSE)/width
  }
  a <- high_low_mean(high,nh)
  b <- high_low_mean(low,nl)
  difference <- a-b
  stopifnot(min(a[,"orient_T"])>10,max(b[,"orient_T"])< -10)
  sizes[c("tiles","more","less")] <- c(nrow(a),sum(difference[,"adult"]>1e-10),
                                         sum(difference[,"adult"]< -1e-10))
  c(sizes,setNames(c(colSums(a),colSums(b),colSums(difference)),keys))
}
