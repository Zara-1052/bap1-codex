# 21_variant/section_21f_midpoints.R
# Do high-quality raw H2A.Z and ATAC fragments identify the same two arms?
# Unit: one pair of eligible lineage arms and one library.
# Inputs: 20a BAM key, 20b fragments, 20f ATAC identity map and 21b windows.
# Outputs: tables/arm_sources.tsv, tables/raw_arms/*.rds and raw_arm_sites.tsv.gz.
# Working directory: research/R
# Rscript 21_variant/section_21f_midpoints.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("20_fragments/fragment_windows.R")
source("21_variant/arm_measurements.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR",file.path(work,"retained/fragments/original"))
out <- "21_variant/tables"
raw_dir <- file.path(out,"raw_arms")
dir.create(raw_dir,recursive=TRUE,showWarnings=FALSE)
chromosomes <- paste0("chr",1:19)
metadata <- fread("20_fragments/tables/local_bams.tsv")
mapping <- fread("20_fragments/tables/ATAC_mapping.tsv")

# 21f.1  Use the verified labels rather than pairing across assays ----
# ATAC collection date identifies an acquisition block, not an animal ID.
z <- metadata[mark == "z", .(name=sample,track,condition=gt,mark,replicate=rep,flowcell_lane)]
atac <- merge(metadata[assay == "ATAC", .(sample,gt,collection)],
              mapping[, .(sample,track)],by="sample")
a <- atac[, .(name=sample,track,condition=gt,mark="atac",
              replicate=as.integer(sub(".*([0-9])$","\\1",sample)),flowcell_lane=as.character(collection))]
libraries <- rbind(z,a)
stopifnot(!anyDuplicated(libraries$track),!anyDuplicated(libraries$name),nrow(z)==10L,nrow(a)==12L)

# Rebuild the eligible queries directly from the per-chromosome records.
centers <- fread(file.path(out,"centers.tsv.gz"))
centers <- centers[reference == "lineage"]
arm_sites <- rbindlist(lapply(chromosomes,function(chr) {
  d <- fread(file.path(out,"arms",paste0(chr,"_support.tsv.gz")))[reference=="lineage" & eligible == TRUE]
  i <- match(d$id,centers$id)
  stopifnot(all(d$chrom == chr),all(centers$chrom[i] == chr),!anyDuplicated(d,by=c("id","band")))
  data.table(id=d$id, band=d$band, chrom=chr, center=centers$center[i],
             lo=distance_bands$lo[d$band+1L],hi=distance_bands$hi[d$band+1L])
}))
print(arm_sites[, .N, by = .(band,lo,hi)])
fwrite(arm_sites,file.path(out,"raw_arm_sites.tsv.gz"),sep="\t")

# 21f.2  Count intervals on both arms at full and collapsed depth ----
# A repeated left coordinate and span count once after endpoint collapse.
# The final row in an endpoint group has the highest minimum mate quality.
count_arms <- function(f, locations, chr_number) {
  center <- f$left + (f$span - 1L) %/% 2L
  keep <- midpoint_filters(f)[c("q30","unique")]
  lo <- locations$lo
  hi <- locations$hi
  anchor <- locations$center
  rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(as.integer(3100+chr_number-1L))
  by_method <- lapply(keep,function(mask) {
    p <- sort.int(as.integer(center[mask]),method="radix")
    left <- midpoint_count(p, anchor - hi, anchor - lo)
    right <- midpoint_count(p, anchor + lo, anchor + hi)
    # Check a fresh window against the two direct predicates.
    i <- as.integer(reticulate::py_to_r(rng$choice(as.integer(length(left))))) + 1L
    stopifnot(left[i] == sum(p >= anchor[i] - hi[i] & p <= anchor[i] - lo[i]),
              right[i] == sum(p >= anchor[i] + lo[i] & p <= anchor[i] + hi[i]))
    cbind(left,right)
  })
  result <- cbind(by_method$q30,by_method$unique)
  colnames(result) <- c("q_left","q_right","u_left","u_right")
  stopifnot(all(result[,1:2] >= result[,3:4]), min(result) >= 0)
  list(counts=result, totals=vapply(keep,sum,numeric(1)))
}

# 21f.3  Retain the autosomal denominator for scaling each preparation ----
count_one_library <- function(meta) {
  cat(format(Sys.time()),meta$name,meta$track,"\n")
  path <- file.path(pair_dir,paste0(meta$name,".parquet"))
  fragments <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  by_chrom <- split(seq_len(nrow(fragments)),fragments$ch)
  counts <- list()
  total <- c(q30=0,unique=0)
  for (j in seq_along(chromosomes)) {
    f <- fragments[by_chrom[[as.character(j)]]]
    locations <- arm_sites[chrom == chromosomes[j]]
    measured <- count_arms(f,locations,j)
    counts[[j]] <- measured$counts
    total <- total + measured$totals
  }
  values <- do.call(rbind,counts)
  stopifnot(nrow(values) == nrow(arm_sites),total["q30"] == sum(fragments$mapq >= 30))
  saveRDS(values,file.path(raw_dir,paste0(meta$track,".rds")))
  measured_depth <- data.table(track=meta$track,n=nrow(values),qual=total["q30"],unique=total["unique"])
  fwrite(measured_depth,file.path(raw_dir,paste0(meta$track,".tsv")),sep="\t")
  measured_depth
}
focus <- Sys.getenv("BAP1_ARM_SAMPLES")
if (nzchar(focus)) libraries <- libraries[name %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
depths <- rbindlist(lapply(seq_len(nrow(libraries)),function(i) count_one_library(libraries[i])))
sources <- merge(libraries,depths,by="track")
print(sources[, .(track,qual,unique,removed=qual-unique)])
if (!nzchar(focus)) fwrite(sources,file.path(out,"arm_sources.tsv"),sep="\t")
cat("Saved paired counts in",raw_dir,"and denominators in",out,"\n")
