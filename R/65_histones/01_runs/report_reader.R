# 65_histones/01_runs/report_reader.R
# Read one DiffBind export while keeping group order, both summit
# and full-peak coordinates, the stored width and row identity.
# Call from the numbered 65c sections in research/R.

raw_columns <- c("seqnames","start","end","width","strand","Conc","Conc_g1_unnamed",
                 "Conc_g2_unnamed","Fold","p.value","FDR")
read_report <- function(path) {
  stream <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"rt")
  first <- strsplit(readLines(stream,n=1L),"\t",fixed=TRUE)[[1L]][1]
  close(stream)
  headed <- first %in% c("seqnames","Summit_Chr","Peak_Chr")
  d <- data.table::fread(path,header=headed,sep="\t",data.table=FALSE,check.names=FALSE,
                          na.strings=c("NA",""),nThread=1L)
  if (!headed) {
    if (ncol(d)!=length(raw_columns)) stop("Unexpected number of headerless fields in ",path)
    names(d) <- raw_columns
  }
  named <- "Peak_Start" %in% names(d)
  key <- if (named) c("Peak_Chr","Peak_Start","Peak_End") else c("seqnames","start","end")
  concentration <- grep("^Conc_",names(d),value=TRUE)
  required <- c(key,"Conc","Fold","p.value","FDR")
  stopifnot(length(concentration)==2L,all(required %in% names(d)))
  out <- data.frame(row=seq_len(nrow(d))-1L,chr=d[[key[1]]],start=d[[key[2]]],end=d[[key[3]]],
     width=d$width,Conc=d$Conc,A=d[[concentration[1L]]],B=d[[concentration[2L]]],
     Fold=d$Fold,p=d$p.value,FDR=d$FDR)
  if (anyNA(out[c("chr","start","end","Fold","FDR")])) stop("Missing tested field in ",path)
  out$significant <- out$FDR<.05
  out$up <- out$significant & out$Fold>0
  out$down <- out$significant & out$Fold<0
  out$coordinate <- paste0(out$chr,":",out$start,"-",out$end)
  if (named) {
    out$summit_chr <- d$Summit_Chr
    out$summit_start <- d$Summit_Start
    out$summit_end <- d$Summit_End
  }
  list(data=out,headed=headed,appended=named,concentration=concentration)
}
# Window centers are coordinates. Missing appended locations do
# not count as shared positions when comparing the two reports.
interval_id <- function(chr,start,end) {
  id <- paste0(chr,":",start,"-",end)
  id[is.na(chr) | is.na(start) | is.na(end)] <- NA_character_
  id
}
