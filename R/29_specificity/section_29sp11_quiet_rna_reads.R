# 29_specificity/section_29sp11_quiet_rna_reads.R
# How many RNA fragments actually overlap the 4 kb quiet controls?
# Unit    a distinct query name with an aligned base in a given window and STAR library
# Inputs  29sp09 rounded positions, 29z08 sample names and size factors, 14 original indexed BAMs
# Outputs 29_specificity/tables/ quiet_rna_counts.tsv.gz, quiet_rna_summary.tsv and quiet_rna_by_site.tsv.gz
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp11_quiet_rna_reads.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_specificity/tables"
regions <- fread(file.path(out,"laas_both_regions.tsv.gz"))
meta <- fread("29_contacts/tables/zic_rna_libraries.tsv")
sources <- fread("29_contacts/tables/zic_bam_sources.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
criteria <- c("quiet","expressed_3","expressed_5","both","new_only","ring_only")
filters <- c("any","primary","unique","mapq30","spliced")

# 29sp11.1  Keep the six disjoint groups of interest ----
# The quiet definition used supporting RNA bins. A site can
# still be touched by a read with several possible placements,
# or by a spliced alignment whose fragment entered a different bin.
include <- rowSums(regions[,..criteria])
stopifnot(max(include)==1L)
fields <- c("chrom","start","end","landmark","part","n_read_max","both_upper_quartile",criteria)
d <- regions[include==1L,..fields]
d[,key:=paste(landmark,part,sep="_")]
d[,group:=criteria[max.col(1*as.matrix(.SD),ties.method="first")],.SDcols=criteria]
setorder(d,chrom,start,end)
sources <- sources[match(meta$sample,sample)]
stopifnot(!anyDuplicated(d$key),all(d$end-d$start==4000L),all(file.size(sources$path)==sources$bytes),
       all(meta$sample==sources$sample),nrow(meta)==14L)
print(d[,.N,by=group])

# 29sp11.2  Count names only when aligned bases touch the interval ----
# Retain PCR duplicates. The broad set permits secondary and
# supplementary records. The stringent sets require a primary
# record and NH=1. Test mapping quality and splicing separately.
windows <- GenomicRanges::GRanges(d$chrom,IRanges::IRanges(d$start+1L,d$end))
flag <- Rsamtools::scanBamFlag(isUnmappedQuery=FALSE,isNotPassingQualityControls=FALSE)
request <- Rsamtools::ScanBamParam(which=windows,flag=flag,tag="NH",
                    what=c("qname","pos","mapq","cigar","flag"))
count_bam <- function(i) {
  chunks <- Rsamtools::scanBam(sources$path[i],param=request)
  stopifnot(length(chunks)==nrow(d))
  reads <- rbindlist(lapply(seq_along(chunks),function(j) {
    x <- chunks[[j]]
    if (!length(x$qname)) return(NULL)
    data.table(window=j,query=x$qname,start=x$pos,cigar=x$cigar,quality=x$mapq,
               flag=x$flag,nh=x$tag$NH)
  }))
  aligned <- GenomicAlignments::cigarRangesAlongReferenceSpace(reads$cigar,pos=reads$start,
                       ops=c("M","=","X"),drop.empty.ranges=TRUE)
  owner <- rep.int(seq_len(nrow(reads)),S4Vectors::elementNROWS(aligned))
  index <- reads$window[owner]
  blocks <- unlist(aligned,use.names=FALSE)
  hit <- which(IRanges::start(blocks)<=d$end[index] & IRanges::end(blocks)>d$start[index])
  z <- reads[unique(owner[hit])]
  z[,primary:=bitwAnd(flag,2304L)==0L]
  stopifnot(!anyNA(z[primary==TRUE,nh]))
  z[,single:=primary & nh==1L]
  z[,splice:=grepl("N",cigar,fixed=TRUE)]
  counted <- z[,.(any=uniqueN(query),primary=uniqueN(query[primary]),
          unique=uniqueN(query[single]),mapq30=uniqueN(query[single & quality>=30L]),
          spliced=uniqueN(query[single & splice])),by=window]
  result <- matrix(0L,nrow(d),length(filters),dimnames=list(NULL,filters))
  result[counted$window,] <- as.matrix(counted[,..filters])
  stopifnot(all(result[,"any"]>=result[,"primary"] & result[,"primary"]>=result[,"unique"]))
  cat(meta$sample[i],nrow(reads),"retrieved records,",sum(result[,"unique"]),"unique assignments\n")
  cbind(d,as.data.table(result),meta[i,.(sample,gt=condition,sf=size_factor)])
}
all <- parallel::mclapply(seq_len(nrow(meta)),count_bam,mc.cores=workers)
bad <- which(!vapply(all,is.data.table,TRUE))
if (length(bad)) stop("Check ",meta$sample[bad[1L]]," ",all[[bad[1L]]])
obs <- rbindlist(all)
write_precise(obs,file.path(out,"quiet_rna_counts.tsv.gz"))

# 29sp11.3  Summarize absence across all libraries and estimate a local change ----
# Use the supplied RNA size factor in each library before averaging
# by genotype. A 0.5 offset goes on each condition mean.
total <- obs[,lapply(.SD,sum),by=.(key,group,both_upper_quartile),.SDcols=filters]
extra <- copy(total[both_upper_quartile==TRUE])
extra[,group:="both_upper_quartile"]
long <- melt(rbind(total,extra),id.vars=c("key","group","both_upper_quartile"),measure.vars=filters,
              variable.name="filter",variable.factor=FALSE)
summary <- long[,.(n=.N,n_zero=sum(value==0),total=sum(value),median=as.numeric(median(value)),
        p90=as.numeric(quantile(value,.9)),max=as.numeric(max(value))),by=.(group,filter)]
obs[,normalized:=unique/sf]
wide <- dcast(obs,key+group~gt,mean,value.var="normalized")
wide[,change:=log2((mut+.5)/(ctrl+.5))]
print(summary[group %in% c("quiet","both_upper_quartile")])
write_precise(summary,file.path(out,"quiet_rna_summary.tsv"))
write_precise(wide,file.path(out,"quiet_rna_by_site.tsv.gz"))
cat("Saved",nrow(obs),"window-library rows in",out,"\n")
