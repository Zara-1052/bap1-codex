# 68_tissues/section_68nt05_cortical_direction.R
# Does the developmental classification change if we measure normal cortex?
# Unit: one Li control library, a shared CpG and its 500 bp mm10 window.
# Inputs: 46e/g control metadata and summed dyads, 01b mm10 grid, 53g and 68ns01 windows.
# Outputs: trajectory/chr*.rds, tables/li_inputs.tsv, li_windows.tsv, li_roles.tsv and li_support.tsv.
# Working directory: research/R
# Rscript 68_tissues/section_68nt05_cortical_direction.R

source("68_tissues/li_trajectory.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
folder <- "68_tissues/trajectory"
dir.create(folder,showWarnings=FALSE)
data.table::setDTthreads(1L)
metadata <- read.delim("46_ring_dna/tables/li_methylc_sources.tsv")
counts <- read.delim("46_ring_dna/tables/li_counts.tsv")
metadata <- metadata[match(li_ids,metadata$gsm),]
counts <- counts[match(li_ids,counts$gsm),]

# 1. Two P39 controls each pool two animals. The other six P0
# controls each represent a single animal. The split screen uses
# alternating P0 replicates and a separate P39 pool.
expected <- c(paste0("MethylC-seq_P39_Control_rep",1:2),paste0("MethylC-seq_P0_Control_rep",1:6))
stopifnot(identical(metadata$gsm,li_ids),all(metadata$published),all(metadata$assembly=="mm10"),
    all(grepl("Sex: male",metadata$sample)),all(metadata$pooled==c(2,2,rep(1,6))),
    all(metadata$title==expected),all(metadata$url==counts$allc),all(metadata$title==counts$sample))
inputs <- data.frame(metadata[c("gsm","series","title")],animals=metadata$pooled,
              sha256=counts$sha256_input,original=metadata$url)
print(inputs[1:4])
write_precise(inputs,file.path(tissue_tables,"li_inputs.tsv"))
roles <- dplyr::bind_rows(lapply(age_screens,function(key) {
  r <- li_roles(key)
  data.frame(split=key,sample=li_ids,screen=seq_along(li_ids) %in% c(r$p0,r$p39))
}))
write_precise(roles,file.path(tissue_tables,"li_roles.tsv"))

# 2. At each eligible site require depth five in both late control
# pools and depth two in all six early controls. Use exactly the
# same CpGs for all library means before testing P39 minus P0.
classify_cortex <- function(chr) {
  d <- linked_chrom(chr)
  grid <- read_sites(chr)$pos
  hit <- match(d$pos,grid)
  stopifnot(!anyNA(hit),!anyDuplicated(hit))
  rate <- matrix(0,length(hit),8,dimnames=list(NULL,li_ids))
  supported <- rep(TRUE,length(hit))
  for (j in 1:8) {
    x <- readRDS(file.path("46_ring_dna/li",li_ids[j],paste0(chr,".rds")))
    stopifnot(nrow(x)==length(grid),all(x[,2]>=x[,1]),min(x)>=0)
    supported <- supported & x[hit,2]>=(if (j<=2) 5L else 2L)
    rate[,j] <- 100*ratio_or_zero(x[hit,1],x[hit,2])
  }
  g <- d$region[supported]
  n <- tabulate(g,nbins=length(d$start))
  sums <- matrix(0,length(n),8,dimnames=list(NULL,li_ids))
  sums[unique(g),] <- rowsum(rate[supported,],g,reorder=FALSE)
  means <- sums/replace(n,n==0,1)
  lab <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$windows
  stopifnot(identical(d$start,lab$start))
  good <- lab$wide & n>=5
  masks <- li_selections(d,good,means)

  # 3. A window can be stable in one tissue and lose in the other.
  # Keep the discordant classifications as well as the overlaps.
  support <- data.frame(chrom=chr,group=sub(":.*","",colnames(masks)),
     split=sub(".*:","",colnames(masks)),tiles=colSums(masks),dyads=as.vector(crossprod(n,1*masks)))
  values <- list(pos=d$pos,rate=rate,supported=supported,start=d$start,n=n,good=good,means=means,masks=masks)
  saveRDS(values,file.path(folder,paste0(chr,".rds")))
  cat(chr,sum(supported),"Li-covered site rows,",sum(good),"eligible windows\n")
  list(support=support,windows=data.frame(chrom=chr,covered=sum(supported),eligible=sum(good)))
}
parts <- parallel::mclapply(autosomes,classify_cortex,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
windows <- dplyr::bind_rows(lapply(parts,"[[","windows"))
support <- dplyr::bind_rows(lapply(parts,"[[","support"))
write_precise(windows,file.path(tissue_tables,"li_windows.tsv"))
write_precise(support,file.path(tissue_tables,"li_support.tsv"))
print(aggregate(cbind(tiles,dyads)~group,subset(support,split=="00"),sum))
cat("Saved independent cortical trajectories in",folder,"\n")
