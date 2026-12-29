# 25_ring1b/section_25ab_window_counts.R
# How many fragments support the RING1B criterion in the developmental DNA screen?
# Unit    One 500 bp tile, four central 250 bp bins and one library.
# Inputs  45l tail union, 46c midpoint grids and 25w1 library identities.
# Outputs 25_ring1b/tables/windows/ panel.rds, window_effects.rds and exclusions.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ab_window_counts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "25_ring1b/tables/windows"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
windows <- as.data.table(readRDS("45_acquisition/tables/windows.rds"))
samples <- fread("25_ring1b/tables/libraries.tsv")
meta <- fread("46_ring_dna/tables/fragment_counts.tsv")[mark %in% c("ring","ring_extra")]
grid_dir <- "46_ring_dna/grids"
sites <- windows[,.(chrom,start)]
key <- c("chrom","start")
stopifnot(!anyDuplicated(sites,by=key),all(sites$start%%250L==0L),!anyDuplicated(meta$sample))
idx <- match(samples$sample,meta$sample)
stopifnot(!anyNA(idx),identical(samples$cond,meta$gt[idx]),all(meta$included[idx]))
depth <- setNames(meta$unique[idx],samples$id)
print(cbind(samples[,.(id,prep,pair)],depth))

# 25ab.1  Count midpoints from 250 bp before to 750 bp after start ----
# Each primary DNA tile is 500 bp wide. In one-based R indices the
# four adjacent bins begin at start/250. Adjacent tiles can therefore
# share two bins. Keep every library separate until normalization.
measure <- function(library) {
  counts <- integer(nrow(sites))
  total <- 0
  for (chr in paste0("chr",1:19)) {
    select <- which(sites$chrom==chr)
    grid <- readRDS(file.path(grid_dir,library,paste0(chr,".rds")))[,"unique"]
    first <- sites$start[select]%/%250L
    stopifnot(all(first>=1L),all(first+3L<=length(grid)))
    counts[select] <- grid[first]+grid[first+1L]+grid[first+2L]+grid[first+3L]
    total <- total+sum(grid)
  }
  stopifnot(total==meta[sample==library,unique])
  as.integer(counts)
}
counts <- vapply(samples$sample,measure,integer(nrow(windows)))
colnames(counts) <- samples$id
print(cbind(sites[1:4],counts[1:4,]))
saveRDS(list(sites=sites,samples=samples,depth=depth,counts=counts),file.path(out,"panel.rds"))

# 25ab.2  The primary contrast uses all three August pairs ----
# Divide each library by its autosomal unique depth before averaging
# within condition. Add 0.25 CPM to the two means only. Require ten
# raw pooled fragments and strictly more than +0.5 log2.
cpm <- sweep(counts,2L,1e6/depth,"*")
contrast <- function(pairs) {
  control <- samples$pair %in% pairs & samples$cond=="ctrl"
  mutant <- samples$pair %in% pairs & samples$cond=="mut"
  c <- rowMeans(cpm[,control,drop=FALSE])
  m <- rowMeans(cpm[,mutant,drop=FALSE])
  pool <- rowSums(counts[,control | mutant,drop=FALSE])
  d <- log2((m+.25)/(c+.25))
  data.table(d,pool,elig=pool>=10L,flag=pool>=10L & d>.5)
}
primary <- contrast(c("p1","p2","p3"))
print(primary[,.N,by=.(eligible=elig,above_threshold=flag)])
print(cbind(sites,primary)[order(abs(d-.5))][1:4])
if (!all(primary$flag==windows$flag_ring & primary$pool==windows$ring_pool)) {
  print(head(sites[primary$flag!=windows$flag_ring | primary$pool!=windows$ring_pool]))
  stop("The acquisition and four-bin definitions disagree")
}

# 25ab.3  Replace the pairs, then hold the number selected constant ----
# Historical column labels refer only to the original exploratory
# pairing. Mutant labels do not establish the Bap1 deletion fraction.
# Keep all ties at the requested rank and inspect the actual set size.
late <- contrast(c("p3","p4"))
early <- contrast(c("p1","p2"))
pairs <- lapply(paste0("p",1:4),contrast)
target <- sum(primary$flag)
cutoff <- function(group) sort(group$d[group$elig],decreasing=TRUE)[target]
threshold <- c(p3p4=cutoff(late),p1p2=cutoff(early))
alternative <- data.table(orig_p1p2p3=primary$flag,deleted_p3p4=late$flag,
  undeleted_p1p2=early$flag,deleted_both_pairs_pos=late$elig & pairs[[3]]$d>.5 & pairs[[4]]$d>0,
  deleted_p3p4_rankmatched=late$elig & late$d>=threshold[1],
  undeleted_p1p2_rankmatched=early$elig & early$d>=threshold[2],
  none_k4_only=TRUE)
effects <- cbind(sites,data.table(d_orig=primary$d,pool_orig=primary$pool,d_del=late$d,pool_del=late$pool,
                d_undel=early$d,pool_undel=early$pool,d_p1=pairs[[1]]$d,d_p2=pairs[[2]]$d,
                d_p3=pairs[[3]]$d,d_p4=pairs[[4]]$d))
print(threshold)
print(colSums(alternative))
print(cor(effects[pool_orig>=10L,.(d_p1,d_p2,d_p3,d_p4)]))
write_precise(data.table(definition=names(alternative),selected=colSums(alternative),threshold=
     c(.5,.5,.5,NA_real_,threshold,NA_real_)),file.path(out,"selection.tsv"))
saveRDS(list(effects=effects,flags=alternative,threshold=threshold),
        file.path(out,"window_effects.rds"))
cat("Saved counts and RING1B decision sets in",out,"\n")
