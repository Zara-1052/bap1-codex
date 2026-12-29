# From research/R in mariner_env   Rscript verification/rna/check_development_inputs.R
# Check the inputs supplied by 41 and 42 to the rare-cell and DNA mixture
# analyses. Test nonempty overlap by counting starts and ends separately.
# All coordinates are half-open. Discrete memberships and counts must
# be exact. A separate mean comparison allows 1e-12 signal units.
source("shared/precision.R")
out <- "verification/rna"
frank <- "41_development/tables/frank"
lineage <- "42_lineage/tables"
atlas <- "60_composition/tables"
state <- "61_state_mixture/tables"
read_frame <- function(folder,name) as.data.frame(readRDS(file.path(folder,paste0(name,".rds"))))
tiles <- read_frame(atlas,"marker_tiles")
context <- read_frame(atlas,"tile_activity")
stopifnot(identical(tiles[c("chrom","start","end")],context[c("chrom","start","end")]))
check <- list()

# 1. Reconstruct the two-window support at every selected Frank locus.
loci <- read_frame(frank,"anchors")
linked <- readRDS(file.path(atlas,"target_windows.rds"))$assays
for (region in c("core","near","local")) {
  width <- read_frame(frank,region)
  stopifnot(all(width$index_anchor==seq_len(nrow(loci))-1L))
  loci[[paste0("n_",region)]] <- width$ncg
}
loci$n_flank <- loci$n_local-loci$n_near
pass <- with(loci,distal & clean & n_core>0 & n_flank>0)
for (class in c("Early","Late","Both","Neither")) {
  name <- paste0("frank_",class)
  a <- linked[[name]]
  b <- loci[pass & loci$ac_class==class,names(a)]
  stopifnot(nrow(a)==nrow(b),all(a==b))
  check[[name]] <- data.frame(check=name,rows=nrow(b),fields=ncol(b),maximum=0)
}
cat("All eligible Frank loci, window memberships and dyad counts agree.\n")

# 2. Recalculate interval membership with sorted endpoints. For a tile
# [a,b), count starts below b minus the number of ends at or below a.
touch <- function(target,pad=0L) {
  hits <- integer(nrow(tiles))
  for (chr in unique(tiles$chrom)) {
    i <- which(tiles$chrom==chr)
    j <- which(target$chrom==chr)
    starts <- sort(target$start[j])
    ends <- sort(target$end[j])
    hits[i] <- findInterval(tiles$end[i]+pad-1L,starts)-findInterval(tiles$start[i]-pad,ends)
  }
  stopifnot(all(hits>=0))
  hits>0
}
check_set <- function(tag,test,stored) {
  if (!all(test==stored)) {
    print(tiles[which(test!=stored)[1],c("chrom","start","end")])
    stop(tag)
  }
  data.frame(check=tag,rows=length(test),fields=1L,maximum=0)
}
check$DHS <- check_set("DHS",touch(subset(loci,P60_support>=2)),context$DHS)
check$noDHS <- check_set("noDHS",!touch(subset(loci,P60_support>=1),1000L),context$noDHS)
summits <- do.call(rbind,lapply(list(loci,read_frame("40_spatial/panels","atac_metadata"),
                                  read_frame("40_spatial/panels","ub_metadata")),
                 function(x) data.frame(chrom=x$chrom,start=x$center-2000L,end=x$center+2001L)))
check$away <- check_set("away",!touch(summits),tiles$away)
peaks <- read_frame(lineage,"anchors")
activity <- read_frame(lineage,"gc_cpm")
stopifnot(all(activity$order==peaks$order))
points <- data.frame(chrom=peaks$chrom,start=peaks$center,end=peaks$center+1L)
female <- activity[["sa036:GC_mature_P63"]]
male <- activity[["sa057:GC_mature_P63"]]
check$mature <- check_set("mature",touch(points[female>=4 & male>=4,]),context$mature)
check$strong <- check_set("strong",touch(points[female>=10 & male>=10,]),context$strong)
check$quiet <- check_set("quiet",!touch(points[female>=1 | male>=1,],1000L),context$quiet)
cat("Six overlapping and excluded sets checked for",nrow(tiles),"tiles.\n")

# 3. Confirm all reference identities from the 42a count matrix. The
# chapter 61 state and away/visibility groups supply separate sums.
x <- read_frame(state,"elements")
common <- intersect(names(peaks),names(x))
stopifnot(nrow(x)==nrow(peaks),!anyDuplicated(x$order))
for (field in common) {
  if (!identical(x[[field]],peaks[[field]])) stop("Element field ",field)
}
check$elements <- data.frame(check="61 elements",rows=nrow(x),fields=length(common),maximum=0)
counts <- readRDS(file.path(lineage,"counts.rds"))
samples <- read_frame(lineage,"samples")
chosen <- read.delim(file.path(state,"states.tsv"))
stopifnot(identical(colnames(counts),samples$key_id),all(colSums(counts)==samples$access_counts),
          identical(rownames(counts)[x$order+1L],x$peak),all(chosen$key_id==samples$key_id[chosen$row+1L]))
for (j in seq_len(nrow(chosen))) {
  z <- counts[x$order+1L,chosen$key_id[j]]
  stopifnot(sum(z[x$clean])==chosen$clean_signal[j],sum(z[x$clear])==chosen$clear_signal[j],
            sum(z[x$clear & x$away])==chosen$anchor_signal[j])
}
check$state <- data.frame(check="61 three state denominators",rows=nrow(chosen),fields=3L,maximum=0)

# 4. Project the independent selections of 15k onto each saved nearby
# track again. The order within each panel must remain unchanged.
members <- read.delim("15_cell_identity/tables/site_membership.tsv.gz")
scores <- read.delim("15_cell_identity/tables/site_libraries.tsv.gz")
near <- read_frame(lineage,"near")
stopifnot(nrow(near)==nrow(peaks),all(near$index_anchor==seq_len(nrow(peaks))-1L))
i <- match(members$order,peaks$order)
stopifnot(!anyNA(i),all(members$peak==peaks$peak[i]),all(members$center==peaks$center[i]),
          all(members$chrom==peaks$chrom[i]),!anyDuplicated(members[c("peak","panel")]))
groups <- split(i,members$panel)
means <- mapply(function(panel,track) mean(near[[track]][groups[[panel]]]),scores$panel,scores$track)
stopifnot(all(scores$n_loci==lengths(groups)[scores$panel]))
delta <- max(abs(means-scores$signal))
stopifnot(is.finite(delta),delta<1e-12)
check$members <- data.frame(check="15k peak selections",rows=nrow(members),fields=4L,maximum=0)
check$signal <- data.frame(check="15k near signals",rows=nrow(scores),fields=1L,maximum=delta)
result <- do.call(rbind,check)
print(result)
write_precise(result,file.path(out,"current_development.tsv"))
