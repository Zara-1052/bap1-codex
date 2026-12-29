# 46_ring_dna/section_46h_joint_grid.R
# Does holding the same CpGs across cortical and cerebellar studies change the estimates?
# Unit: a labeled summit, window and library under two distinct coverage rules.
# Inputs: 01b/c lab grid and counts, 46a peaks, 46f cortical measurements.
# Outputs: 46_ring_dna/tables/{anchors.rds,joint.rds,joint_support.tsv}.
# Working directory: research/R
# Rscript 46_ring_dna/section_46h_joint_grid.R

source("46_ring_dna/summit_dna.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"peaks.rds"))
pools <- dna_pools()
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The lab set uses all shared measured dyads with a nonzero count
# denominator. The joint set additionally requires all eight cortical calls.
one_chromosome <- function(chr) {
  i <- which(sites$chrom==chr)
  center <- sites$center[i]
  grid <- observed_dyads(chr,pools)
  shared <- complete.cases(grid$gu)
  lab <- summit_means(grid$pos,grid$lab,center)
  together <- cbind(grid$lab[shared, ],grid$gu[shared, ])
  both <- summit_means(grid$pos[shared],together,center)
  stopifnot(all(lab$n>=both$n),all(is.finite(lab$percent[,1:3, ])))
  cat(chr,length(grid$pos),"lab sites,",sum(shared),"joint,",grid$n_removed,"missing denominators\n")
  list(i=i,lab=lab,both=both,support=data.frame(chrom=chr,lab=length(grid$pos),joint=sum(shared),centers=length(i)))
}
by_chr <- parallel::mclapply(autosomes,one_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chr,is.list,TRUE))
if (length(bad)) stop(by_chr[[bad[1]]])
support <- do.call(rbind,lapply(by_chr,"[[","support"))
print(colSums(support[-1]))
data.table::fwrite(support,file.path(tables,"joint_support.tsv"),sep="\t")

# 2. Return measurements to original panel order. Retain the different
# denominators at every site and inspect where coverage disappears.
lab <- array(NA_real_,c(nrow(sites),4L,48L),dimnames=list(NULL,summit_zones,lab_fields(pools)))
joint <- array(NA_real_,c(nrow(sites),4L,56L),dimnames=list(NULL,summit_zones,c(lab_fields(pools),gu_ids)))
n <- array(0L,c(nrow(sites),4L,2L),dimnames=list(NULL,summit_zones,c("lab","gu")))
for (piece in by_chr) {
  lab[piece$i,, ] <- piece$lab$percent
  joint[piece$i,, ] <- piece$both$percent
  n[piece$i,,"lab"] <- piece$lab$n
  n[piece$i,,"gu"] <- piece$both$n
}
for (name in summit_zones) {
  s <- n[,name,"lab"]
  g <- n[,name,"gu"]
  same <- which(s==g & g>0)
  stopifnot(max(abs(lab[same,name, ] - joint[same,name,1:48]))<2e-5)
  if (name %in% c("core","flank")) {
    removed <- sites[[paste0("n_",name)]]-s
    stopifnot(min(removed)>=0)
    cat(name,sum(removed),"old fractions without raw coverage\n")
  }
  sites[[paste0("N_",name)]] <- s
  sites[[paste0("gu_N_",name)]] <- g
}
print(head(sites[sites$gu_N_core==0,c("panel","row","chrom","center","N_core","gu_N_core")]))
saveRDS(sites,file.path(tables,"anchors.rds"))
saveRDS(list(lab=lab,joint=joint,n=n,row=sites$row,center=sites$center),file.path(tables,"joint.rds"))
cat("Two complete panels saved in",tables,"\n")
