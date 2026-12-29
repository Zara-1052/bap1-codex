# 45_acquisition/section_45t_external_dyads.R
# Which older whole-cerebellum WGBS and TAB reads cover orthologous CpGs?
# Unit: one library and mm10 dyad, keeping modified and total counts.
# Inputs: 45s sample manifest and Bismark files, 46d reciprocal maps.
# Outputs: 45_acquisition/tab/<GSM>/chr*.rds and tables/TAB_{by_chr,grid}.tsv.
# Working directory: research/R
# Rscript 45_acquisition/section_45t_external_dyads.R

source("shared/older_dyads.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
folder <- "45_acquisition/tab"
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/acquisition")
samples <- read.delim(file.path(tables,"TAB_files.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
auto <- paste0("chr",1:19)
maps <- setNames(lapply(auto,read_dyad_map),auto)
stopifnot(all(samples$assembly=="mm9"))
dir.create(folder,recursive=TRUE,showWarnings=FALSE)

# 1. Sum both strands of a dyad only after verifying the recorded base.
# Keep technical libraries separate. A denominator of zero means uncovered.
align_one <- function(x,map) {
  y <- bismark_index(x$pos,map$mm9)
  matched <- y$valid
  target <- map$index[pmax(1L,y$i)]
  kept <- which(matched & !is.na(target))
  m <- x$m
  depth <- m+x$u
  counts <- matrix(0L,nrow=length(map$mm10),ncol=2L,dimnames=list(NULL,c("m","n")))
  totals <- rowsum(cbind(m[kept],depth[kept]),target[kept],reorder=FALSE)
  counts[as.integer(rownames(totals)), ] <- totals
  stopifnot(all(counts[,1]<=counts[,2]),sum(counts[,1])==sum(m[kept]),sum(counts[,2])==sum(depth[kept]))
  # Test the coordinate convention by shifting every record one base.
  left <- sum(bismark_index(x$pos-1L,map$mm9)$valid)
  right <- sum(bismark_index(x$pos+1L,map$mm9)$valid)
  qc <- data.frame(records=nrow(x),coverage=sum(depth),ref_cg=sum(matched),ref_depth=sum(depth[matched]),
    plus=sum(matched & y$offset==1L),included=length(kept),kept_m=sum(m[kept]),kept_n=sum(depth[kept]),
    one_off_left=left,one_off_right=right,off_single=sum(!matched & depth==1L),
    dyads=sum(counts[,2]>0),max_depth=max(counts[,2]))
  stopifnot(qc$ref_cg>.95*qc$records,qc$ref_cg>1.4*max(left,right))
  list(qc=qc,counts=counts)
}

# 2. A percentage already printed by Bismark is a consistency check.
# Use the integer columns for pooling and subsequent depth thresholds.
read_one <- function(i) {
  gsm <- samples$gsm[i]
  directory <- file.path(folder,gsm)
  dir.create(directory,showWarnings=FALSE)
  x <- data.table::fread(file.path(input,samples$file[i]),header=FALSE,sep="\t",
        col.names=c("chrom","pos","end","percent","m","u"),showProgress=FALSE)
  stopifnot(all(x$end==x$pos),all(x$pos>=1L),min(x$m,x$u)>=0L,all(x$m+x$u>0L))
  calculated <- 100*x$m/(x$m+x$u)
  stopifnot(all(abs(calculated-x$percent)<=1e-7+1e-9*abs(x$percent)))
  by_chr <- split(seq_len(nrow(x)),x$chrom)
  records <- list()
  for (chr in auto) {
    calls <- x[by_chr[[chr]]]
    stopifnot(nrow(calls)>0,all(diff(calls$pos)>0L))
    aligned <- align_one(calls,maps[[chr]])
    saveRDS(aligned$counts,file.path(directory,paste0(chr,".rds")))
    records[[chr]] <- data.frame(chrom=chr,gsm,aligned$qc)
  }
  qc <- do.call(rbind,records)
  cat(gsm,nrow(x),"records, retained mean",sum(qc$kept_m)/sum(qc$kept_n),
      "singletons among omitted",sum(qc$off_single)/sum(qc$records-qc$ref_cg),"\n")
  list(checks=qc,manifest=data.frame(gsm,source=samples$sha256[i],n_rows=nrow(x)))
}
out <- parallel::mclapply(seq_len(nrow(samples)),read_one,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(out,is.list,TRUE))
if (length(bad)) stop(samples$gsm[bad[1]]," ",out[[bad[1]]])
write_precise(do.call(rbind,lapply(out,"[[","checks")),file.path(tables,"TAB_by_chr.tsv"))
write_precise(do.call(rbind,lapply(out,"[[","manifest")),file.path(tables,"TAB_grid.tsv"))
cat("Saved unpooled counts in",folder,"\n")
