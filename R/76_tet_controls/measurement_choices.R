# 76_tet_controls/measurement_choices.R
# Compare the same molecules or change one rule at a time. The
# chemical channels are ordered OxBS (M), BS (S), with signed H=S-M.
source("75_shared_regions/comparable_dyads.R")
control_root <- "76_tet_controls"
control_tables <- file.path(control_root,"tables")
technical_panels <- function() readRDS(file.path(control_tables,"technical_regions.rds"))
quality_panels <- function() readRDS(file.path(control_tables,"quality_regions.rds"))
control_support <- c(WT1="single",WT2="single",both="six",pool="pooled")

# One column per estimate, one row per measured strand or dyad.
# Keep each control's own proportions. A pooled WT estimate combines
# counts first. An equal WT mean averages the two proportions.
chemical_levels <- function(C,n) {
  stopifnot(all(n>0L),ncol(n) %in% c(4L,6L))
  fractions <- C/n
  levels <- function(name,x) {
    m <- x[,1]
    s <- x[,2]
    h <- s-m
    y <- cbind(m,s,h,clip=pmax(h,0),one=s*(1-m))
    colnames(y) <- paste0(name,"_",colnames(y))
    y
  }
  tk <- levels("tk",fractions[,1:2,drop=FALSE])
  wt1 <- fractions[,3:4,drop=FALSE]
  if (ncol(n)==4L) return(cbind(tk,levels("wt",wt1)))
  wt2 <- fractions[,5:6,drop=FALSE]
  individual <- cbind(levels("wt1",wt1),levels("wt2",wt2))
  after <- (individual[,"wt1_clip"]+individual[,"wt2_clip"])/2
  merged <- (C[,3:4,drop=FALSE]+C[,5:6,drop=FALSE])/(n[,3:4,drop=FALSE]+n[,5:6,drop=FALSE])
  cbind(tk,individual,levels("mean",(wt1+wt2)/2),mean_after_clip=after,levels("wt",merged))
}

# The strand rule asks for the same orientation in every measurement
# including the deposited PC profiles. The dyad rule adds raw counts
# over both orientations and uses only the matched published strands.
measurement_choices <- function(data,profiles,policy,control,layer) {
  count <- choose_control(policy,control)
  strand <- layer=="strand"
  if (strand) {
    rows <- which(shared_channels(count$n) & as.vector(t(profiles$measured)))
    dyad <- (rows+1L)%/%2L
    index <- unique(dyad)
    plus <- match(2L*index-1L,rows)
    minus <- match(2L*index,rows)
    valid <- (!is.na(plus))+(!is.na(minus))
    stopifnot(all(valid>0L))
    add_strands <- function(z) {
      a <- z[plus, ,drop=FALSE]
      b <- z[minus, ,drop=FALSE]
      a[is.na(plus), ] <- 0
      b[is.na(minus), ] <- 0
      a+b
    }
  } else {
    count <- dyad_counts(count)
    index <- rows <- which(shared_channels(count$n))
  }
  if (!length(index)) return(NULL)
  C <- count$C[rows, ,drop=FALSE]
  n <- count$n[rows, ,drop=FALSE]
  measures <- chemical_levels(C,n)

  # The deposited tracks are the same WT and TKO profiles even if
  # only one WT library is used for the raw support restriction.
  published <- function(stage,mark="h") {
    x <- profiles$raw[,,stage,mark]
    if (strand) return(x[cbind(dyad,2L-rows%%2L)])
    observed <- profiles$measured[index, ,drop=FALSE]
    x <- x[index, ,drop=FALSE]
    x[!observed] <- 0
    # This route added two stored values at single precision. The
    # double sum in 75b was used by a different historical program.
    float32(x[,1]+x[,2])/rowSums(observed)
  }
  reference <- cbind(pub_wt=published("wt"),pub_tk=published("tk"),
       p7=published("p7"),p0=published("p0"),
       pub_wt_m=published("wt","m"),pub_tk_m=published("tk","m"))
  averaged <- function(v) if (strand) add_strands(v)/valid else v
  reads <- function(v) if (strand) add_strands(v) else v
  # Lab values already represent a dyad. Never double a lab pool
  # just because the public tracks have two measured orientations.
  lab_h <- rowMeans(profiles$lab[index,13:16,2])/1000-rowMeans(profiles$lab[index,9:12,2])/1000
  reads_C <- reads(C)
  reads_n <- reads(n)
  labels <- if (ncol(n)==6L) pc_channels else c("tkOx","tkBs","refOx","refBs")
  colnames(reads_C) <- paste0("reads_",labels,"_C")
  colnames(reads_n) <- paste0("reads_",labels,"_n")
  list(index=index,rows=rows,layer=layer,levels=averaged(measures),reference=averaged(reference),
       lab=lab_h,counts=cbind(reads_C,reads_n),n_strands=if (strand) valid else NULL)
}

# R1 repeated molecules are an alternative estimator at the *same*
# positions selected after duplicate removal. They do not change
# the dyads, raw support or reference pool used in this comparison.
keep_repeated <- function(observed,paired,control) {
  counts <- choose_control(paired,control)
  if (observed$layer=="dyad") counts <- dyad_counts(counts)
  i <- observed$rows
  levels <- chemical_levels(counts$C[i, ,drop=FALSE],counts$n[i, ,drop=FALSE])
  levels <- levels[,grepl("_h$|_clip$",colnames(levels)),drop=FALSE]
  if (observed$layer=="strand") {
    levels <- rowsum(levels,(i+1L)%/%2L,reorder=FALSE)/observed$n_strands
    rownames(levels) <- NULL
  }
  colnames(levels) <- paste0("repeated_",colnames(levels))
  levels
}
