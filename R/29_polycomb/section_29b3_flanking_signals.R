# 29_polycomb/section_29b3_flanking_signals.R
# Does focal signal track a broader change tens or hundreds of kilobases away?
# Unit    an eligible summit or TSS with left and right 1 kb tiles at one distance
# Inputs  29b1 landmarks, 03b tile matrices and 29c04 masks
# Outputs 29_polycomb/tables/rings/ distances, available tiles and per-landmark measurements by chromosome
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b3_flanking_signals.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("29_polycomb/landmark_signals.R")
source("29_polycomb/flank_tiles.R")
out <- "29_polycomb/tables/rings"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
landmarks <- "29_polycomb/tables/landmarks"
masks <- readRDS("29_coding/tables/masks.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
chromosomes <- autos
focus <- Sys.getenv("BAP1_GRID_CHROMOSOMES")
if (nzchar(focus)) chromosomes <- intersect(autos,strsplit(focus,",",fixed=TRUE)[[1L]])
stopifnot(length(chromosomes)>0L)

# 29b3.1  Locate the interval of interest and the gap around it ----
# The first ring begins three tiles away so no tile intersects the
# 4,001 bp centered window, even when the summit sits at a tile edge.
# The 11–50 kb aggregate is also retained for later predictions.
anchors <- rbindlist(lapply(names(panels),function(label) {
  x <- readRDS(file.path(landmarks,paste0(label,"_anchor.rds")))
  x[eligible==TRUE,.(assay,landmark,chrom,center)]
}))
stopifnot(!anyDuplicated(anchors$landmark))
print(anchors[,.(n=.N),by=assay])
print(ring_boundaries)
example <- anchors[1L]
print(example)
print(tile_bounds(example$center,ceiling(example$center/1000)+51L,11L,50L))

# 29b3.2  Build a common support with different measurement weights ----
# A valid tile with no measured CpG still contributes its chromatin.
# DNA fractions first regain the number of contributing sites as a
# weight, then divide by the pooled number of common CpGs.
tile_totals <- function(x) {
  stopifnot(all(x$start==(seq_len(nrow(x))-1L)*1000L))
  valid <- clear_of_masks(x,masks) & x$end-x$start==1000L
  dna <- as.matrix(x[,..dna_fields])
  stopifnot(all((rowSums(is.finite(dna))==ncol(dna))==(x$ncg>0L)))
  dna[!is.finite(dna)] <- 0
  values <- cbind(tiles=1,nref=x$nref,ncg=x$ncg,dna*x$ncg,as.matrix(x[,..histone_fields]))
  values[!valid,] <- 0
  stopifnot(all(is.finite(values)))
  values
}

# 29b3.3  Average the two sides together after recording each side's support ----
# Require 70% of the requested tiles separately on the left and right.
# Keep inadequate rows marked so the loss from this rule is inspectable.
summarize_ring <- function(positions,counts,limits) {
  totals <- counts$total
  n <- totals[,"tiles"]
  sites <- totals[,"ncg"]
  heights <- totals[,histone_fields,drop=FALSE]/ifelse(n>0,n,NA_real_)
  fractions <- totals[,dna_fields,drop=FALSE]/ifelse(sites>0,sites,NA_real_)
  x <- as.data.table(cbind(heights,fractions))
  marks <- mark_means(x)
  dna <- dna_means(x)
  threshold <- .7*(limits$high-limits$low+1L)
  keys <- data.table(landmark=positions$landmark,left_tiles=as.integer(counts$left),
       right_tiles=as.integer(counts$right),adequate=pmin(counts$left,counts$right)>=threshold,
       nref=as.integer(totals[,"nref"]),ncg=as.integer(sites))
  # The archived main distances retain every individual library.
  # Other rings retain individual me3 libraries and a subset of means.
  if (limits$ring %in% c("k3_5","k6_10","k11_50")) {
    raw <- names(x)
    shared <- grep("_(lm|lc|ld|av)$",names(marks),invert=TRUE,value=TRUE)
  } else {
    raw <- grep("^adult_me3",histone_fields,value=TRUE)
    shared <- grep("^(me3|ac|ub|e_me3|atac|k36me2|k36me3)_",names(marks),value=TRUE)
  }
  samples <- x[,lapply(.SD,float32),.SDcols=raw]
  cbind(keys,samples,marks[,..shared],dna)
}

# 29b3.4  Compare prefix subtraction with direct indices on each chromosome ----
chromosome_rings <- function(chr) {
  sites <- anchors[chrom==chr]
  tiles <- as.data.table(read_tiles(chr))
  stopifnot(all(tiles$chrom==chr))
  values <- tile_totals(tiles)
  rm(tiles)
  prefix <- tile_prefix(values)
  colnames(prefix) <- colnames(values)
  summary <- probes <- list()
  for (i in seq_len(nrow(ring_boundaries))) {
    span <- ring_boundaries[i]
    bounds <- tile_bounds(sites$center,nrow(values),span$low,span$high)
    counts <- both_sides(prefix,bounds)
    probes[[span$ring]] <- check_flank_rows(values,bounds,counts$total,sites$landmark)
    panel <- summarize_ring(sites,counts,span)
    stopifnot(!anyDuplicated(names(panel)),identical(panel$landmark,sites$landmark))
    destination <- file.path(out,paste0(span$ring,"_",chr,".rds"))
    saveRDS(panel,destination)
    summary[[i]] <- data.table(chrom=chr,ring=span$ring,n=nrow(panel),adequate=sum(panel$adequate))
  }
  cat(chr,nrow(sites),"landmarks measured at",nrow(ring_boundaries),"distances\n")
  list(support=rbindlist(summary),probes=rbindlist(probes,idcol="ring"))
}
pieces <- parallel::mclapply(chromosomes,chromosome_rings,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(chromosomes[bad[1]]," ",pieces[[bad[1]]])
support <- rbindlist(lapply(pieces,"[[","support"))
probes <- rbindlist(lapply(pieces,"[[","probes"))
print(support[,.(n=sum(n),adequate=sum(adequate)),by=ring])
if (length(chromosomes)==19L) {
  write_precise(support,file.path(out,"ring_n.tsv"))
  write_precise(probes,file.path(out,"direct_probes.tsv"))
}
cat("Saved flanking measurements in",out,"\n")
