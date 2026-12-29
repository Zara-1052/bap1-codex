# 53_sequence/external_effects.R
# Turn observed library-level slopes into signed public contrasts.
# Each input has dimensions model term, measurement, deletion and screen.
# The group labels name the Bap1 reference locations, even when a different
# species of DNA or different tissue supplies the measurement.
source("53_sequence/sequence_effects.R")
public_contrasts <- function(b,source) {
  read_column <- function(i) {
    z <- b[,i, , ,drop=FALSE]
    dim(z) <- c(dim(b)[1],20L,dim(b)[4])
    z
  }
  average <- function(i) Reduce("+",lapply(i,read_column))/length(i)
  values <- list()
  # Gu values are stored as fractions of modified CG after scaling to
  # percent. The additional tissue panel in 54 reuses this exact coding.
  if (source %in% c("gu","dnmt")) {
    wt <- average(1:2)
    a1 <- average(3:4)
    a2 <- average(5:6)
    dn <- average(7:8)
    values <- list("Gu_WT total"=wt,"Gu_a1 total"=a1-wt,"Gu_a2 total"=a2-wt,
        "Gu_a1dN total"=dn-wt,"Gu_a1_vs_a2 total"=a1-a2,"Gu_dN_vs_a1 total"=dn-a1)
  }
  if (source %in% c("li","li39","dnmt")) {
    offset <- if (source=="dnmt") 8L else 0L
    wt <- average(offset+1:2)
    ko <- average(offset+3:4)
    values <- c(values,list("Li_WT39 total"=wt,"Li_KO39 total"=ko,"Li39 total"=ko-wt))
    if (dim(b)[2]-offset==12L) {
      young <- average(offset+5:10)
      young_ko <- average(offset+11:12)
      values <- c(values,list("Li_WT0 total"=young,"Li_KO0 total"=young_ko,"Li0 total"=young_ko-young,
                 "Li_age total"=wt-young,"Li_difference total"=(ko-wt)-(young_ko-young)))
    }
  }
  if (source=="dnmt_held") {
    values <- list("Li_WT39_held total"=read_column(1),"Li_KO39_held total"=read_column(2),
                   "Li39_held total"=read_column(2)-read_column(1))
  }
  if (source=="he") {
    stopifnot(dim(b)[2]==16)
    types <- c("total","H","total_depth","H_depth")
    for (j in 1:4) {
      start <- c(1,2,9,10)[j]
      early <- average(start+c(0,2))
      late <- average(start+c(4,6))
      values[paste(c("He7","He79","He_age"),types[j])] <- list(early,late,late-early)
    }
  }
  if (source %in% c("pc4","pc6")) {
    # Oxidative BS estimates M. BS estimates total. Their difference is
    # a signed H estimate and can be negative. Never clip to zero.
    if (source=="pc6") {
      values[["PC_KO depth"]] <- average(7:8)
      values[["PC_WT depth"]] <- average(9:12)
    }
    groups <- if (source=="pc6") 1:3 else 1:2
    m <- lapply(groups,function(i) read_column(2*i-1))
    t <- lapply(groups,function(i) read_column(2*i))
    assays <- list(M=m,total=t,H=Map("-",t,m))
    for (marker in names(assays)) {
      q <- assays[[marker]]
      control <- Reduce("+",q[-1])/length(q[-1])
      values[paste(c("PC_WT","PC_KO","PC_effect"),marker)] <- list(control,q[[1]],q[[1]]-control)
      if (source=="pc6") values[paste(c("PC_KO_WT1","PC_KO_WT2"),marker)] <-
                   list(q[[1]]-q[[2]],q[[1]]-q[[3]])
    }
  }
  if (!length(values)) stop("No comparison specified for ",source)
  values
}
report_public <- function(prefix,b) {
  values <- public_contrasts(b,prefix$source)
  keys <- do.call(rbind,strsplit(names(values)," ",fixed=TRUE))
  z <- array(NA_real_,c(dim(b)[1],length(values),20L,dim(b)[4]),
               dimnames=list(dimnames(b)[[1]],names(values),NULL,NULL))
  for (i in seq_along(values)) z[,i, , ] <- values[[i]]
  list(effects=coefficient_table(prefix,z,keys[,1],keys[,2]),
       observed=coefficient_table(prefix,b,rep("obs",dim(b)[2]),as.character(seq_len(dim(b)[2])-1L)))
}
