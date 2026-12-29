# 49_four_dna/section_49a_matching_flanks.R
# How much DNA is observed at the summit and in the flanking histone tiles?
# Unit: a 4,001 bp summit region or two groups of eight 1 kb tiles.
# Inputs: 45a library order, 48a/b regions, 01b/c dyads and original mm10 masks.
# Outputs: 49_four_dna/tables/{flank_membership.tsv.gz,tile.rds,raw_check.tsv,overlap.tsv}
# Working directory: research/R
# Rscript 49_four_dna/section_49a_matching_flanks.R

suppressPackageStartupMessages(library(dplyr))
source("48_inside_genes/gene_pieces.R")
source("shared/dyad_counts.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
inside <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
x <- readRDS(file.path(inside,"four_genes.rds"))$main
coordinates <- data.table::fread(file.path(inside,"four_coordinates.tsv.gz"),data.table=FALSE)
earlier <- readRDS(file.path(inside,"four_dna.rds"))
pools <- read.delim("45_acquisition/tables/libraries.tsv")
grid <- read.delim("45_acquisition/tables/tiles.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
stopifnot(all(pools$offset==0:15),all(pools$stage==rep(c("P12","adult"),each=8)),
  all(pools$condition==rep(rep(c("control","mutant"),each=4),2)),
  all(pools$sex==rep(rep(c("female","male"),each=2),4)),
  all(pools$batch==c(rep(3,8),rep(1:2,4))),all(sub(".*-","",pools$sample_id[1:8])==rep(1:2,4)))

# 1. Offset the 1 kb tile containing the summit. These flanks differ
# from the exact ±2–10 kb bands in 48a. Require all sixteen pieces.
offsets <- c(-10:-3,3:10)
tiles <- x[rep(seq_len(nrow(x)),each=16),c("landmark","chrom","center")]
tiles$offset <- rep(offsets,nrow(x))
tiles <- tiles %>% mutate(start=(center%/%1000L+offset)*1000L,end=start+1000L,
    side=if_else(offset<0,"left","right"))
stopifnot(all(tiles$end<=tiles$center-2000L | tiles$start>=tiles$center+2001L))
masks <- blocked_intervals()
for (name in names(masks)) tiles[[name]] <- overlaps_bed(tiles,masks[[name]])
tiles$valid <- !(tiles$cre | tiles$artifact | tiles$gap)
data.table::fwrite(tiles,file.path(tables,"flank_membership.tsv.gz"),sep="\t")
flank <- tiles %>% group_by(landmark,chrom,side) %>%
  summarise(start=min(start),end=max(end),valid=all(valid),n=n(),.groups="drop") %>% mutate(part="tile")
stopifnot(all(flank$n==8L),nrow(flank)==2*nrow(x))
coverage <- flank %>% group_by(landmark) %>% summarise(tile_ok=all(valid),.groups="drop")
support <- x %>% select(landmark,chrom,center) %>% mutate(index=row_number()) %>%
  left_join(coverage,by="landmark",relationship="one-to-one") %>% group_by(chrom) %>%
  arrange(center,.by_group=TRUE) %>% mutate(isolated=(center-lag(center,default=-500000000L)>22000) &
                     (lead(center,default=500000000L)-center>22000)) %>%
  ungroup() %>% arrange(index) %>% select(-index)
print(count(support,tile_ok,isolated))
print(head(filter(support,!tile_ok)))
fields <- c("landmark","chrom","start","end","part")
regions <- bind_rows(filter(coordinates,part %in% c("window","flank","gene","distant_body"))[fields],
                     flank[fields])

# 2. Recount each slice directly. Sum percentages in the named segment
# first. Concatenate the segments only after checking which sites are
# shared. The comparison with 48b uses those independently grouped means.
recount <- function(intervals,pos,percent) {
  bounds <- site_bounds(pos,intervals$start,intervals$end)
  selected <- rep(bounds$left,bounds$n)+sequence(bounds$n)
  seen <- logical(length(pos))
  seen[selected] <- TRUE
  parent <- unique(intervals$landmark)
  g <- match(intervals$landmark,parent)
  sums <- matrix(0,nrow(intervals),ncol(percent))
  a <- rowsum(percent[selected,,drop=FALSE],rep(seq_len(nrow(intervals)),bounds$n))
  sums[as.integer(rownames(a)), ] <- a
  n <- as.vector(rowsum(bounds$n,g,reorder=FALSE))
  stopifnot(all(n>0))
  rate <- rowsum(sums,g,reorder=FALSE)/n
  colnames(rate) <- pool_columns
  list(dna=data.frame(landmark=parent,rate,n,row.names=NULL),seen=seen)
}
one_chromosome <- function(chr) {
  raw <- common_dyads(chr,pools)
  stopifnot(length(raw$pos)==grid$dyads[grid$chrom==chr])
  fractions <- lapply(raw$counts[c("total","mc","hmc")],function(a) 100*(a/raw$depth))
  percent <- do.call(cbind,fractions)[,as.vector(t(matrix(1:48,nrow=16)))]
  stopifnot(min(percent)>=0,max(percent)<=100)
  q <- regions[regions$chrom==chr, ]
  checks <- seen <- list()
  for (part in unique(q$part)) {
    obs <- recount(q[q$part==part, ],raw$pos,percent)
    seen[[part]] <- obs$seen
    error <- NA_real_
    if (part=="tile") {
      measured <- obs$dna
    } else {
      ref <- earlier[earlier$scope==part, ]
      j <- match(obs$dna$landmark,ref$landmark)
      stopifnot(!anyNA(j),all(ref$n[j]==obs$dna$n))
      error <- max(abs(as.matrix(obs$dna[pool_columns])-as.matrix(ref[j,pool_columns])))
      if (error>=1e-8) stop(chr," ",part," discrepancy ",error)
    }
    checks[[part]] <- data.frame(chrom=chr,part,n=nrow(obs$dna),calls=sum(obs$dna$n),
                                 unique=sum(obs$seen),max_error=error)
  }
  stopifnot(!any(seen$distant_body & (seen$window | seen$flank)))
  overlap <- data.frame(chrom=chr,center_tile=sum(seen$window & seen$tile),
                        distant_tile=sum(seen$distant_body & seen$tile))
  cat(chr,"tile sites",sum(seen$tile),"shared with distant DNA",overlap$distant_tile,"\n")
  list(tile=measured,checks=bind_rows(checks),audit=overlap)
}
results <- parallel::mclapply(grid$chrom,one_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(grid$chrom[bad]);stop(results[[bad[1]]])}
measured <- bind_rows(lapply(results,"[[","tile"))
tiles <- inner_join(measured,support,by="landmark",relationship="one-to-one")
stopifnot(nrow(tiles)==nrow(x))
write_precise(bind_rows(lapply(results,"[[","checks")),file.path(tables,"raw_check.tsv"))
write_precise(bind_rows(lapply(results,"[[","audit")),file.path(tables,"overlap.tsv"))
saveRDS(tiles,file.path(tables,"tile.rds"))
cat(nrow(tiles),"tile comparisons in",tables,"\n")
