# 26_igg/section_26v_deletion_counts.R
# What do the Bap1 marker ratios look like in labelled samples?
# Does one fewer base in the core or the original P12 read-1 rule
# change those calibrations?
# Unit: one track or a unique fragment in the chr14 marker region.
# Inputs: 26u window definition, laboratory FASTA, IgG and adult plots,
# 20b original BAM reprocessing with both read-1 orientations.
# Outputs: tables/deletion/ paired rule and boundary measurements,
# per-region fragment identities, 500 bp profiles and raw core intervals.
# Working directory: research/R
# Rscript 26_igg/section_26v_deletion_counts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
out <- "26_igg/tables/deletion"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
core <- fread("26_igg/tables/markers/intervals.tsv")[marker=="Bap1"]
fasta <- Sys.getenv("BAP1_MASKED_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
fragments <- Sys.getenv("BAP1_PAIR_DIR")
if (!nzchar(fragments)) stop("Set BAP1_PAIR_DIR to the chromosome-sorted 20b fragment files")
profile <- seq.int(31243000L,31268000L,by=500L)
plots <- Sys.getenv("BAP1_PLOT_DIR","/data/rs_256/genomewide_plots")
atac <- paste0("ATAC",rep(c("ctrl","mut"),each=6L),1:6)
tracks <- c(setNames(igg_paths(),c("IgG1","IgG2")),setNames(file.path(plots,paste0(atac,".bw")),atac),ub_paths())
starts <- c(verifier=core$start+1L,original=core$start)
exposure <- vapply(starts,function(i) readable_bases(fasta,"chr14",i,core$end),numeric(1L))
print(exposure)

# 26v.1  Retain the verifier's direct, single-precision per-base sum ----
# The original audit integrated intervals at full precision and used
# the longer [31254032,31256791) core. The separate reviewer used
# [31254033,31256791) and summed base values in float32.
area32 <- function(bw,chr,left,right) {
  y <- bw$values(chr,as.integer(left),as.integer(right),numpy=TRUE)
  as.numeric(reticulate::py_to_r(np$nansum(y,dtype="float32")))
}
regions <- raw <- intervals <- list()
for (name in names(tracks)) {
  file <- tracks[[name]]
  b <- bw_reader$open(file)
  flank <- area32(b,"chr14",core$flank1_start,core$flank1_end)+
           area32(b,"chr14",core$flank2_start,core$flank2_end)
  group <- if (startsWith(name,"IgG")) "IgG" else paste("adult",if(startsWith(name,"ATAC"))"ATAC" else "H2AK119ub",
        if(grepl("mut",name,ignore.case=TRUE))"mut" else "ctrl",sep="_")
  if (group=="IgG") {
    values <- vapply(head(profile,-1L),function(p)area32(b,"chr14",p,p+500L),numeric(1L))
    raw[[name]] <- data.table(track=name,start=head(profile,-1L),sum=values)
    limits <- data.table(region=c("core","flank1","flank2"),
               left=c(min(starts),core$flank1_start,core$flank2_start),
               right=c(core$end,core$flank1_end,core$flank2_end))
    for (i in 1:3) {
      z <- as.data.table(read_bigwig(file,"chr14",limits$left[i],limits$right[i]))[value>0]
      intervals[[paste(name,i)]] <- cbind(track=name,limits[i],z)
    }
  }
  for (method in names(starts)) {
    kc <- area32(b,"chr14",starts[method],core$end)
    regions[[paste(name,method)]] <- data.table(track=name,group,core=kc,flank,
           unit=if(group=="IgG")"value*bp" else "bigwig",boundary=method,release="track",
           ratio=(kc/exposure[method])/(flank/core$flank))
  }
  b$close()
}
bigwig <- rbindlist(regions)
write_precise(bigwig,file.path(out,"plotted_ratios.tsv"))
write_precise(rbindlist(intervals),file.path(out,"intervals.tsv"))
write_precise(rbindlist(raw),file.path(out,"bap1_profile_500bp.tsv"))

# 26v.2  Recover the release present at the time of the P12 check ----
# The earlier 20b reconstruction preserves the sign of read-1 template
# length. Apply the quality filter first, then remove duplicate
# endpoints under each release separately. The midpoint of an
# even-length pair uses the right central base.
early <- CJ(mark=c("H2AK119ub","H3K27ac","H3K27me3"),genotype=c("Ctrl","Mut"),rep=1:4)
early[,track:=paste0(mark,"Early",genotype,rep)]
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
measured <- contributions <- list()
for (i in seq_len(nrow(early))) {
  lib <- early[i]
  path <- file.path(fragments,paste0(lib$track,".parquet"))
  # Restrict I/O to chromosome 14. All site filters below are in R.
  target <- reticulate::tuple("ch","==",14L)
  source <- pq$read_table(path,columns=as.list(c("ch","left","span","q1","tlen_pos")),
                 filters=list(target),use_threads=FALSE)
  d <- as.data.table(reticulate::py_to_r(source$to_pandas(use_threads=FALSE)))
  stopifnot(all(d$ch==14L))
  d <- d[q1>=30 & span>0L & span<65535L]
  d[,mid:=left+span%/%2L]
  d <- d[mid>=core$flank1_start & mid<core$flank2_end]
  d[,in_flank:=(mid<core$flank1_end | mid>=core$flank2_start)]
  for (rule in c("positive_tlen","both_signs")) {
    x <- if (rule=="positive_tlen") d[tlen_pos==1L] else copy(d)
    x <- unique(x,by=c("left","span"))
    for (method in names(starts)) {
      selected <- x$mid>=starts[method] & x$mid<core$end
      kc <- sum(selected)
      kf <- sum(x$in_flank)
      key <- paste(lib$track,rule,method)
      measured[[key]] <- data.table(track=lib$track,group=paste("P12",lib$mark,tolower(lib$genotype),sep="_"),
                core=kc,flank=kf,unit="fragments",boundary=method,release=rule,
                ratio=if(kf>0)(kc/exposure[method])/(kf/core$flank) else NA_real_)
      contributions[[key]] <- cbind(track=lib$track,release=rule,boundary=method,in_core=selected,x)
    }
  }
  cat(format(Sys.time()),lib$track,nrow(d),"local observations before duplicate collapse\n")
}
p12 <- rbindlist(measured)
result <- rbind(bigwig,p12)
print(result[boundary=="verifier",.(core=sum(core),flank=sum(flank),median=median(ratio)),by=.(group,release)])
write_precise(rbindlist(contributions),file.path(out,"fragment_addresses.tsv.gz"))
write_precise(result,file.path(out,"marker_ratios.tsv"))
wide <- dcast(result,track+group+unit+release~boundary,value.var=c("core","ratio"))
wide[,shift:=ratio_verifier-ratio_original]
write_precise(wide,file.path(out,"core_boundary_effects.tsv"))
cat("Saved the two window starts and read-1 rules in",out,"\n")
