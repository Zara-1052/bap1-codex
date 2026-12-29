# 69_granule_dna/event_sources.R
# Match full event files to the pre-existing laboratory targets before
# duplicate filtering. A duplicate key cannot span two different dyads.
source("69_granule_dna/paired_windows.R")
source("69_granule_dna/read_blocks.R")

laboratory_targets <- function(chr,selected,mapped) {
  lab <- readRDS(file.path(selected,paste0(chr,".rds")))
  methbase <- readRDS(file.path(mapped,paste0(chr,".rds")))
  # 56c stores the zero-based index on the common mm10 grid. 62k
  # already remapped the mm39 Methbase tracks to this same grid.
  i <- lab$grid+1L
  stopifnot(all(diff(lab$pos)>1L),identical(lab$pos,methbase$pos10[i]),
            identical(methbase$ages,c("P7","P21")),identical(lab$labels,colnames(lab$masks)),
            all(rowSums(lab$masks)>0),all(lab$region==500L*(lab$pos%/%500L)))
  frame <- lab[c("pos","region","chrom","code","shift","grid","masks")]
  frame$meth <- methbase$counts[i,,,drop=FALSE]
  stopifnot(all(frame$meth[,,"modified"]<=frame$meth[,,"depth"]))
  frame
}

# Decode two 32-bit words as four unsigned 16-bit pieces. Checking
# every event before selecting target positions also detects malformed
# events that could otherwise disappear at the match.
granule_events <- function(path,site,size,bytes,sha256) {
  if (!file.exists(path) || file.size(path)!=bytes || bytes%%8!=0 ||
      block_digest(path)!=sha256) stop("Changed or incomplete event file ",path)
  v <- matrix(readBin(path,integer(),n=bytes/2L,size=2L,signed=FALSE,endian="little"),nrow=4L)
  stopifnot(ncol(v)==bytes/8)
  pos <- v[3,]+65536L*v[4,]
  low <- v[1,]
  high <- v[2,]
  offset <- (high%/%32L)%%1024L
  insert <- low%/%2048L+32L*(high%%32L)
  quality <- low%%128L
  bad <- which(pos<0L | pos+1L>=size | insert<74L | insert>1000L | offset>=insert | quality<20L)
  if (length(bad)) stop("Invalid event ",bad[1]," in ",path)
  at <- match(pos,site)
  i <- which(!is.na(at))
  data.frame(row=i,site=at[i],pos=pos[i],reverse=high[i]%/%32768L,offset=offset[i],
             length=insert[i],quality=quality[i],retained=(low[i]%/%1024L)%%2L,
             mate=(low[i]%/%512L)%%2L,block=(low[i]%/%128L)%%4L)
}

# Pool the lanes of a preparation in run order. For any chosen record,
# (run, first, chromosome, row) identifies the physical eight bytes.
assay_events <- function(chr,panel,size,manifest,folder) {
  inputs <- manifest[manifest$file==paste0(chr,".ev"),]
  stopifnot(nrow(inputs)>0,!anyDuplicated(inputs[c("run","first")]),
            identical(order(inputs$run,inputs$first),seq_len(nrow(inputs))))
  rows <- lapply(seq_len(nrow(inputs)),function(i) {
    f <- inputs[i,]
    path <- file.path(folder,f$run,sprintf("%.0f",f$first),f$file)
    calls <- granule_events(path,panel$pos,size,f$bytes,f$sha256)
    calls$run <- rep(f$run,nrow(calls))
    calls$first <- rep(f$first,nrow(calls))
    calls$lane <- rep(f$lane,nrow(calls))
    calls
  })
  data.table::rbindlist(rows) |> as.data.frame()
}
