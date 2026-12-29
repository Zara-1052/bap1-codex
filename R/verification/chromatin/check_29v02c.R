# Rscript verification/chromatin/check_29v02c.R from research/R
# Exhaustive independent verification from the two FASTAs. The
# historical record reports lengths and counts but no start positions.
# Work in batches of one million candidate starts. All predicates and
# recorded base counts must match as integers.
source("verification/chromatin/compare_tables.R")
primary <- paste0(Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),".fa")
other <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
record <- "../investigations/polycomb/logs/reference_mask_probe.txt"
target <- fread(record,skip=1L,header=FALSE,col.names=c("chrom","bp","lab_N","core_N","other_mismatch","extra_N"))
base <- "29_visibility/historical"
out <- "verification/chromatin/history/check_probe"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ranges <- fread(file.path(base,"probe_locations.tsv"))
common <- fread(file.path(base,"shared_starts.tsv"))
reference <- fread(paste0(other,".fai"),header=FALSE)
lookup <- fread(paste0(primary,".fai"),header=FALSE)
stopifnot(all(reference$V2[match(target$chrom,reference$V1)]==lookup$V2[match(target$chrom,lookup$V1)]))
sizes <- reference$V2[match(target$chrom,reference$V1)]
locations <- list()
N <- charToRaw("N")
for (i in seq_len(nrow(target))) {
  row <- target[i]
  chr <- row$chrom
  n <- sizes[i]
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n))
  a <- charToRaw(as.character(Rsamtools::scanFa(primary,param=region)[[1L]]))
  b <- charToRaw(as.character(Rsamtools::scanFa(other,param=region)[[1L]]))
  stopifnot(length(a)==n,length(b)==n,!any(a!=N & a!=b),row$other_mismatch==0L)
  hidden <- c(0L,cumsum(a==N & b!=N))
  candidates <- lapply(seq(0L,n-row$bp,by=1000000L),function(begin) {
    k <- begin:min(n-row$bp,begin+999999L)
    k[hidden[k+row$bp+1L]-hidden[k+1L]==row$extra_N]
  })
  starts <- unlist(candidates,use.names=FALSE)
  x <- ranges[chrom==chr]
  expanded <- unlist(Map(seq.int,x$first_start,x$last_start),use.names=FALSE)
  stopifnot(length(starts)==sum(x$n_starts),identical(starts,expanded))
  hits <- data.table(chrom=chr,start=starts,end=starts+row$bp,extra_N=row$extra_N)
  rm(hidden,a,candidates)
  gc()
  core <- c(0L,cumsum(b==N))
  hits[,core_N:=core[end+1L]-core[start+1L]]
  hits[,lab_N:=core_N+extra_N]
  hits[,whole_record:=core_N==row$core_N & lab_N==row$lab_N]
  locations[[chr]] <- hits
  rm(core,b)
  gc()
  cat(chr,n-row$bp+1L,"starts tested,",nrow(hits),"extra matches,",sum(hits$whole_record),"all counts matched\n")
}
all <- rbindlist(locations)
fwrite(all,file.path(out,"candidates.tsv"),sep="\t")
combined <- all[whole_record==TRUE,.(chromosomes=uniqueN(chrom)),by=.(start,end)][chromosomes==nrow(target)]
combined[,joint_candidates:=min(sizes-target$bp)+1L]
compare_tables("common",common,combined,c("start","end"),directory=out)
observed <- all[combined,on=c("start","end")][,.(chrom,bp=end-start,lab_N,core_N,other_mismatch=0L,extra_N)]
compare_tables("base_counts",observed,target,"chrom",directory=out)
stopifnot(nrow(combined)==1L)
print(combined)
cat("Unique under the common-start assumption. No historical command inferred.\n")
