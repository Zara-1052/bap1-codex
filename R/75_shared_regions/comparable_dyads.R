# 75_shared_regions/comparable_dyads.R
# A single position order for raw events, the deposited PC tracks
# and the 16 lab pools. The old raw grids alternate plus and minus.
source("74_tet_reads/channel_counts.R")
common_dir <- "75_shared_regions"
common_tables <- file.path(common_dir,"tables")
measured <- function(chr) readRDS(file.path(common_dir,"strands",paste0(chr,".rds")))
read_policies <- c("r1","r2","r1_or_r2")
raw_supports <- c(WT1="matched4",WT2="matched4",both="matched6",pool="pooled")
control_names <- c(WT1="WT1",WT2="WT2",both="both",pool="both")
raw_policy <- function(data,policy) {
  if (policy!="r1_or_r2") return(data[[policy]])
  x <- data$r1
  absent <- x$n==0L
  x$n[absent] <- data$r2$n[absent]
  x$C[absent] <- data$r2$C[absent]
  x
}
# Keep the two controls, pick one, or pool their molecule counts.
# Pooling and averaging proportions answer different questions.
choose_control <- function(x,control) {
  if (control=="both") return(x)
  if (control=="pool") return(pool_controls(x))
  cols <- switch(control,WT1=1:4,WT2=c(1:2,5:6))
  stopifnot(length(cols)==4)
  list(n=x$n[,cols,drop=FALSE],C=x$C[,cols,drop=FALSE])
}

# Index the deposited profiles and the lab rates separately.
# A lab value is an integer in thousandths. Each group uses four
# pools. The mean is taken before conversion to a DNA fraction.
profile_data <- function(chr,input) {
  pc <- pc_dna(chr)
  lab <- read_sites(chr)
  i <- input$dyad
  stopifnot(identical(pc$pos,lab$pos),identical(pc$pos[i],input$pos),
            all(lab$common[i]),identical(dimnames(lab$milli)[[2]],pc_libraries()$sample_id))
  raw <- pc$raw[i, , , ,drop=FALSE]
  observed <- strand_intersection(raw,pc_stages)
  stopifnot(all(observed==input$measured))
  list(raw=raw,lab=lab$milli[i, , ,drop=FALSE],measured=observed)
}
profile_fractions <- function(data,single_sum=FALSE) {
  result <- list()
  strands <- data$measured
  n <- rowSums(strands)
  stopifnot(all(n>0))
  for (stage in pc_stages) for (mark in pc_marks) {
    x <- data$raw[,,stage,mark]
    x[!strands] <- 0
    total <- x[,1]+x[,2]
    if (single_sum) total <- float32(total)
    result[[paste(stage,mark,sep="_")]] <- total/n
  }
  for (age in c("eC","eK","aC","aK")) {
    cols <- which(pc_libraries()$group==age)
    stopifnot(length(cols)==4L)
    for (j in 1:2) result[[paste(age,pc_marks[j],sep="_")]] <- rowMeans(data$lab[,cols,j])/1000
  }
  do.call(cbind,result)
}
# Return full precision per-dyad fractions. When both controls are
# observed separately, average their two clipped values *after*
# clipping. Do not use the same operation for a pooled comparator.
observed_fractions <- function(data,rows) {
  value <- data$C[rows, ,drop=FALSE]/data$n[rows, ,drop=FALSE]
  stopifnot(all(is.finite(value)))
  methyl <- value[,seq(1,ncol(value),2),drop=FALSE]
  total <- value[,seq(2,ncol(value),2),drop=FALSE]
  signed <- total-methyl
  result <- list()
  fields <- list(m=methyl,s=total,h=signed,clip=pmax(signed,0))
  for (name in names(fields)) {
    f <- fields[[name]]
    result[[paste0("obsTK_",name)]] <- f[,1]
    result[[paste0("obsWT_",name)]] <- rowMeans(f[,-1L,drop=FALSE])
  }
  do.call(cbind,result)
}
