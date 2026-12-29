# 44_valleys/section_44e_cortical_support.R
# Which RING1B and H2AK119ub summits are measurable in both cortical studies?
# Unit: one summit, one window, one library and one shared-support rule.
# Inputs: 46a summits, 46f Gu fractions, 46g Li counts, 01b/c lab CpGs.
# Outputs: 44_valleys/tables/{P39,P39Gu,both,bothGu}_joint.rds and li_grid.tsv.
# Working directory: research/R
# Rscript 44_valleys/section_44e_cortical_support.R

source("46_ring_dna/summit_dna.R")
tables <- "44_valleys/tables"
li_folder <- "46_ring_dna/li"
peaks <- readRDS("46_ring_dna/tables/peaks.rds")
li <- read.delim("46_ring_dna/tables/li_counts.tsv")
pools <- dna_pools()
panels <- c("P39","P39Gu","both","bothGu")
chromosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
stopifnot(all(grepl("P39",li$sample)==(seq_len(nrow(li))<=4L)))
print(li[c("gsm","sample","coverage","rate")])

# 1. The Li counts use all reference CpGs. Restrict by coordinate,
# then impose ≥5 reads in each P39 library. A second panel requires
# at least two reads in each of the eight P0 libraries as well.
matched_chromosome <- function(chr) {
  observations <- observed_dyads(chr,pools,total_only=TRUE)
  pos <- observations$pos
  at <- match(pos,read_sites(chr)$pos)
  stopifnot(!anyNA(at))
  counts <- lapply(li$gsm,function(id)
      readRDS(file.path(li_folder,id,paste0(chr,".rds")))[at, ,drop=FALSE])
  m <- do.call(cbind,lapply(counts,function(x) x[,"modified"]))
  n <- do.call(cbind,lapply(counts,function(x) x[,"coverage"]))
  percent <- 100*m/ifelse(n>0,n,NA_real_)
  colnames(percent) <- li$gsm
  p39 <- rowSums(n[,1:4]<5)==0
  both <- p39 & rowSums(n[,5:12]<2)==0
  gu <- complete.cases(observations$gu)
  support <- list(P39=p39,P39Gu=p39 & gu,both=both,bothGu=both & gu)

  # 2. Average each study over the very same CpGs. Reuse the untyped
  # inclusive lab total and the four disjoint or nested regions of 46h.
  i <- which(peaks$chrom==chr)
  sets <- qc <- list()
  for (name in panels) {
    use <- support[[name]]
    libraries <- if (startsWith(name,"P39")) 1:4 else 1:12
    matrix <- cbind(observations$lab[use, ],percent[use,libraries])
    if (endsWith(name,"Gu")) matrix <- cbind(matrix,observations$gu[use, ])
    stopifnot(all(is.finite(matrix)),min(matrix)>=0,max(matrix)<=100.00001)
    groups <- summit_means(pos[use],matrix,peaks$center[i])
    size <- groups$n
    qc[[name]] <- data.frame(mode=name,chrom=chr,sites=sum(use),full_lab=length(pos),
      centers=sum(size[,"core"]>0),near=sum(size[,"near"]>0),flank=sum(size[,"flank"]>0),
      paired=sum(size[,"core"]>0 & size[,"flank"]>0))
    sets[[name]] <- groups
  }
  cat(chr,"CpGs per definition",vapply(support,sum,numeric(1)),"\n")
  list(i=i,sets=sets,qc=do.call(rbind,qc))
}
results <- parallel::mclapply(chromosomes,matched_chromosome,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(results,is.list,TRUE))
if (length(failed)) stop(results[[failed[1]]])
grid <- do.call(rbind,lapply(results,"[[","qc"))
print(aggregate(cbind(sites,centers,paired)~mode,grid,sum))
data.table::fwrite(grid,file.path(tables,"li_grid.tsv"),sep="\t")

# 3. A missing window is unobserved in all samples under that rule.
# Keep the counts and original panel rows alongside the measurements.
for (name in panels) {
  labels <- dimnames(results[[1]]$sets[[name]]$percent)[[3]]
  observations <- array(NA_real_,c(nrow(peaks),4,length(labels)),dimnames=list(NULL,summit_zones,labels))
  n <- matrix(0L,nrow(peaks),4L,dimnames=list(NULL,summit_zones))
  for (part in results) {
    x <- part$sets[[name]]
    stopifnot(identical(dimnames(x$percent)[[3]],labels))
    observations[part$i,, ] <- x$percent
    n[part$i, ] <- x$n
  }
  stopifnot(all(is.na(observations)==rep(n==0,length(labels))))
  saveRDS(list(observations=observations,n=n,samples=labels,rows=peaks$row,centers=peaks$center),
          file.path(tables,paste0(name,"_joint.rds")))
}
cat("Four cortical comparisons saved in",tables,"\n")
