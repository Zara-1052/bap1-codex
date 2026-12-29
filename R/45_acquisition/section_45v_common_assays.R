# 45_acquisition/section_45v_common_assays.R
# Which DNA comparisons can be made on exactly the same genomic sites?
# Unit: one 500 bp tile or 401 bp RING1B window under a coverage rule.
# Inputs: 01b/c/e lab and pilot counts, 45a tiles, 45t external counts,
# 45u early-only positions and 46d reciprocal dyads.
# Outputs: 45_acquisition/outside/*.rds and tables/independent_grid.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45v_common_assays.R

source("45_acquisition/trajectories.R")
source("shared/dyad_counts.R")
source("shared/older_dyads.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
directory <- "45_acquisition/outside"
dir.create(directory,recursive=TRUE,showWarnings=FALSE)
samples <- read.delim(file.path(tables,"TAB_files.tsv"))
grid <- read.delim(file.path(tables,"TAB_grid.tsv"))
peaks <- readRDS(file.path(tables,"ring_early_only.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pilot_names <- c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")
pilot_pairs <- list(b1=c(1,4),b2=c(2,3))
public_pairs <- c("W7_1","T7_1","W7_2","T7_2","W79_1","T79_1","W79_2","T79_2")
lab_fields <- as.vector(rbind(paste0("total",0:15),paste0("hmc",0:15)))
pools <- dna_pools()
stopifnot(identical(samples$gsm,grid$gsm),all(samples$sha256==grid$source),
  identical(samples$gsm,paste0("GSM",4154654L+which(1:15 %% 4L!=0))),
  all(samples$technical==rep(0:2,4)),all(samples$assay==rep(c("WGBS","TAB","TAB"),4)),
  all(samples$rep==rep(rep(1:2,each=3),2)),all(samples$week==rep(c(7,79),each=6)))
print(samples[c("gsm","week","rep","assay","technical")])

# 1. A summit can recur across discovery splits. Measure it once. Use
# the stable RING1B row to link back to each assignment in 45u.
locations <- unique(peaks[c("chrom","center","row")])
stopifnot(!anyDuplicated(locations$row))
anchors <- transform(locations,start=center-200L,end=center+201L,id=row)
anchors <- anchors[order(anchors$chrom,anchors$start), ]
cat(nrow(anchors),"distinct RING1B sites across",nrow(peaks),"summit assignments\n")

# 2. The He TAB libraries contain two technical runs per sample.
# Sum numerators and depths separately. The second pilot count column
# holds unmodified reads, so its denominator is m + u.
assay_counts <- function(chr,dyads) {
  id <- paste0(chr,".rds")
  external <- read_dyad_map(chr)$mm10
  i <- match(dyads$pos,external)
  stopifnot(!anyNA(i),all(external[i]==dyads$pos))
  parts <- lapply(samples$gsm,function(gsm)
    readRDS(file.path("45_acquisition/tab",gsm,id))[i,,drop=FALSE])
  pooled <- list()
  for (j in seq(1L,12L,3L)) {
    pooled[[length(pooled)+1L]] <- parts[[j]]
    pooled[[length(pooled)+1L]] <- parts[[j+1L]]+parts[[j+2L]]
  }
  stopifnot(all(Reduce("+",parts)==Reduce("+",pooled)))
  names(pooled) <- public_pairs
  pilots <- readRDS(file.path("01_measurements/wgbs",id))
  stopifnot(identical(dimnames(pilots$counts)[[2]],pilot_names),all(pilots$pos==dyads$reference))
  where <- match(dyads$pos,pilots$pos)
  pair <- function(j) {
    m <- pilots$counts[where,j,"m"]
    n <- m+pilots$counts[where,j,"u"]
    stopifnot(min(m)>=0L,all(n>=m))
    cbind(m,n)
  }
  observed <- lapply(pilot_pairs,function(indices)
    setNames(lapply(indices,pair),c("pilot_control","pilot_mutant")))
  list(he3=pooled,he5=pooled,b1=observed$b1,b2=observed$b2)
}

# 3. Use one vote per passing dyad, holding positions fixed in the lab
# and the comparison assay. Accumulate columns in binary64 source order,
# then match the single-precision storage boundary of the original tables.
average_at <- function(pos,values,regions) {
  np <- reticulate::import("numpy",convert=FALSE)
  bounds <- site_bounds(pos,regions$start,regions$end)
  count <- bounds$n
  n <- ifelse(count>0,count,NA_real_)
  out <- regions[c("chrom","start","end","id")]
  out$n <- count
  best <- which.max(count)
  test <- which(pos>=regions$start[best] & pos<regions$end[best])
  for (name in names(values)) {
    y <- values[[name]]
    prefix <- c(0,array_from_file(np$cumsum(np$array(y),dtype="float64")))
    result <- (prefix[bounds$right+1L]-prefix[bounds$left+1L])/n
    if (length(test)) stopifnot(abs(result[best]-mean(y[test]))<=1e-6+1e-5*abs(mean(y[test])))
    stopifnot(all(is.finite(result)==(count>0)))
    out[[name]] <- float32(result)
  }
  out
}
measure_chromosome <- function(chr) {
  x <- common_dyads(chr,pools)
  sources <- assay_counts(chr,x)
  tiles <- read_500(chr)
  tiles <- tiles[tiles$clean & tiles$n>=5L,c("chrom","start","end","n",lab_fields)]
  tiles$id <- tiles$start%/%500L
  query <- list(tiles=tiles,sites=anchors[anchors$chrom==chr, ])
  rows <- list()
  for (mode in names(sources)) {
    threshold <- switch(mode,he3=3L,he5=5L,1L)
    mat <- sources[[mode]]
    keep <- Reduce("&",lapply(mat,function(z) z[,"n"]>=threshold))
    depth <- lapply(mat,function(z) z[keep,"n"])
    values <- lapply(mat,function(z) 100*z[keep,"m"]/z[keep,"n"])
    stopifnot(min(vapply(values,min,0.0))>=0,max(vapply(values,max,0.0))<=100)
    values[paste0(names(depth),"_depth")] <- depth
    for (j in 1:16) for (form in c("total","hmc"))
      values[[paste0(form,j-1L)]] <- 100*x$counts[[form]][keep,j]/x$depth[keep,j]
    for (category in names(query)) {
      regions <- query[[category]]
      current <- average_at(x$pos[keep],values,regions)
      if (category=="tiles") {
        same <- current$n==regions$n
        stopifnot(any(same),max(abs(as.matrix(current[same,lab_fields])-as.matrix(regions[same,lab_fields])))<2e-5)
      }
      file <- file.path(directory,paste0(chr,"_",category,"_",mode,".rds"))
      saveRDS(current,file)
      rows[[length(rows)+1L]] <- data.frame(chrom=chr,category,mode,cpg=sum(keep),windows=nrow(current),
        any_cg=sum(current$n>0),three=sum(current$n>=3),five=sum(current$n>=5),
        unique_calls=sum(vapply(depth,sum,numeric(1))),bytes=file.size(file),
        sha256=digest::digest(file=file,algo="sha256"))
    }
  }
  cat(chr,"complete",length(rows),"coverage comparisons\n")
  do.call(rbind,rows)
}
results <- parallel::mclapply(paste0("chr",1:19),measure_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) {print(bad);stop(results[[bad[1]]])}
manifest <- do.call(rbind,results)
print(aggregate(cbind(cpg,windows,any_cg,three,five)~category+mode,manifest,sum))
write_precise(manifest,file.path(tables,"independent_grid.tsv"))
cat("Saved per-mode matched positions in",directory,"\n")
