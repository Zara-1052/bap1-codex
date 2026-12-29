# 69_age_transfer/section_69at06_chr18_endpoints.R
# Do literal forward-genome fragment bounds recover the strand counts?
# Unit    One CpG, strand and interval, pooled over both lanes of a library.
# Inputs  Original packed chromosome 18 records, 69gd02 manifest and 56c targets.
# Outputs 69_age_transfer/tables/{chr18_counts.rds,chr18_support.tsv,chr18_example.tsv}.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at06_chr18_endpoints.R

source("shared/precision.R")
source("shared/geo_records.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
blocks <- file.path(work,"retained/granule_dna/blocks")
manifest <- read.delim("69_granule_dna/tables/raw_inputs_all.tsv")
out <- "69_age_transfer/tables"
chr <- "chr18"
size <- read.delim(paste0(file.path(work,"reference_data/mm10.fa"),".fai"),header=FALSE)
width <- size$V2[size$V1==chr]
pos <- readRDS(file.path("56_direction/selected",paste0(chr,".rds")))$pos
levels <- c("P7_BS","P7_OxBS","P21_BS","P21_OxBS")
stopifnot(length(width)==1L,!is.unsorted(pos,strictly=TRUE))

# 1. Decode the two 32-bit pieces independently, starting at the bytes.
# Restrict to exact forward C positions before computing physical ends.
read_endpoints <- function(row) {
  folder <- file.path(blocks,row$run,sprintf("%.0f",row$first))
  name <- paste0(chr,".ev")
  path <- file.path(folder,name)
  receipt <- jsonlite::read_json(file.path(folder,"receipt.json"))
  stopifnot(file_sha(path)==receipt$parts[[name]],file.size(path)==8*receipt$events[[chr]])
  v <- matrix(as.integer(readBin(path,"raw",n=file.size(path))),nrow=8L)
  site <- v[5,]+256L*v[6,]+65536L*v[7,]+16777216L*v[8,]
  index <- findInterval(site,pos)
  candidate <- which(index>0L & pos[pmax(1L,index)]==site)
  lower <- v[1,candidate]+256*v[2,candidate]+65536*v[3,candidate]+16777216*v[4,candidate]
  strand <- lower%/%2^31
  offset <- (lower%%2^31)%/%2^21
  span <- (lower%%2^21)%/%2^11
  retained <- (lower%%2^11)%/%2^10
  stopifnot(all(offset>=0L & offset<span & span<=1000L))

  # A minus call is at site+1. Moving offset bases toward the right
  # locates the final covered base, hence right = site+2+offset.
  site <- site[candidate]
  left <- ifelse(strand==0L,site-offset,site+2L+offset-span)
  stopifnot(all(left>=0L & left+span<=width))
  data.frame(run=row$run,first=row$first,event=candidate,site,index=index[candidate],strand,
             left,right=left+span,retained)
}

# 2. Keep the first eligible record at each literal interval. A change
# in retained state, mate, window or quality does not create a new key.
counts <- array(0L,c(length(pos),4L,2L,2L),dimnames=list(NULL,levels,c("plus","minus"),c("T","C")))
support <- list()
for (k in seq_along(levels)) {
  rows <- manifest[paste(manifest$stage,manifest$chemical,sep="_")==levels[k],]
  rows <- rows[order(rows$run,rows$first),]
  events <- do.call(rbind,lapply(seq_len(nrow(rows)),function(i) read_endpoints(rows[i,])))
  key <- events[c("site","strand","left","right")]
  first <- !duplicated(key)
  if (k==1L) {
    i <- which(!first)[1]
    example <- events[events$site==events$site[i] & events$strand==events$strand[i],]
    print(head(example))
    write_precise(example,file.path(out,"chr18_example.tsv"))
  }
  for (side in 0:1) for (state in 0:1) {
    selected <- first & events$strand==side & events$retained==state
    counts[,k,side+1L,state+1L] <- tabulate(events$index[selected],nbins=length(pos))
  }
  stopifnot(sum(counts[,k,,])==sum(first),sum(counts[,k,,"C"])==sum(events$retained[first]))
  support[[k]] <- data.frame(chrom=chr,library=levels[k],blocks=nrow(rows),raw=nrow(events),
              kept=sum(first),retained=sum(events$retained[first]))
}
print(do.call(rbind,support))
write_precise(do.call(rbind,support),file.path(out,"chr18_support.tsv"))
saveRDS(list(pos=pos,counts=counts),file.path(out,"chr18_counts.rds"))
cat("Saved",sum(counts),"calls at",length(pos),"target positions in",out,"\n")
