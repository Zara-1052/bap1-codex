# 44_valleys/section_44c_region_classes.R
# Which low regions are broad, deep and densely observed enough to call valleys?
# Unit: a reference segment under one control half and cutoff.
# Inputs: 44a controls, 44b segments, mm10 gap and artifact masks.
# Outputs: 44_valleys/tables/{regions.rds,region_counts.tsv,long_low.tsv.gz}.
# Working directory: research/R
# Rscript 44_valleys/section_44c_region_classes.R

suppressPackageStartupMessages(library(dplyr))
source("shared/external_sites.R")
source("shared/precision.R")
source("44_valleys/segmentation.R")
tables <- "44_valleys/tables"
directory <- "44_valleys/segments"
gap_file <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/mm10_gaps.bed")
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1)
manifest <- read.delim(file.path(tables,"segments_all.tsv"))
gaps <- data.table::fread(gap_file,header=FALSE,select=1:3,col.names=c("chrom","start","end"),
                          data.table=FALSE)
cat("Gap BED",digest::digest(file=gap_file,algo="sha256"),"\n")
landmarks <- external_landmarks(mariner)

# 1. Reconstruct the midpoint of each edge from the nearest covered
# cytosines. This catches a one-base error even if site membership is unchanged.
annotate_intervals <- function(record, input) {
  path <- file.path(directory,record$file)
  stopifnot(unname(tools::md5sum(path)) == record$md5)
  x <- data.table::fread(path,data.table=FALSE)
  depth <- input[,paste0(record$source,"_depth")]
  keep <- depth >= 5
  p <- input[keep,"pos"]
  counts <- input[keep,paste0(record$source,"_mod")]
  bounds <- site_bounds(p,x$start,x$end)
  i <- bounds$left + 1L
  j <- bounds$right
  stopifnot(all(x$first==p[i]), all(x$last==p[j]),
    all(x$start == round((p[pmax(1,i-1)]+p[i]+2)/2)-1L),
    all(x$end == round((p[j]+p[pmin(length(p),j+1)]+2)/2)),
    all(x$N==site_sum(depth[keep],bounds)),all(x$M==site_sum(counts,bounds)),
    all(x$n==bounds$n), all(abs(x$pmeth-x$M/x$N) < 1e-12))

  # 2. A sparse run can bridge a long unmeasured stretch. A dense valley
  # has no spacing above 1 kb and at least five covered sites per kb.
  spacing <- diff(p)
  max_gap <- vapply(seq_along(i),function(k) max(spacing[i[k]:(j[k]-1L)]),numeric(1))
  x <- x %>% mutate(width=end-start,cut=round(record$cut*100),source=record$source,
      max_gap=max_gap,low_region=TRUE,umr=type=="UMR",
      valley=umr & width>=5000 & pmeth<=.15,
      dense_valley=valley & max_gap<=1000 & n*1000>=width*5,
      canyon=umr & width>=3500 & pmeth<=.10 & n*1000>=width*5,
      long=width>=2000)
  stopifnot(sum(x$valley)==record$valleys,sum(x$umr)==record$umrs)
  x
}
check_chr <- function(chr) {
  input <- read_discovery(chr)
  i <- which(manifest$chrom==chr)
  result <- bind_rows(lapply(i,function(k) annotate_intervals(manifest[k, ],input)))
  cat(chr,nrow(result),"regions,",sum(result$valley),"valleys\n")
  result
}
chromosomes <- sort(unique(manifest$chrom),method="radix")
parts <- parallel::mclapply(chromosomes,check_chr,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(parts,is.data.frame,TRUE))
if (length(failed)) stop(chromosomes[failed[1]], " ",parts[[failed[1]]])

# 3. Preserve masked observations. The region ID is assigned before the
# eligibility test in chromosome name order (chr1, chr10, ..., chr2, ...).
regions <- bind_rows(parts)
regions <- bind_cols(regions,artifact_overlap(regions,landmarks))
regions$gaps <- overlaps_bed(regions,gaps)
regions$eligible <- regions$clean & !regions$gaps
regions$id <- seq_len(nrow(regions)) - 1L
counts <- regions %>% group_by(source,cut,eligible) %>%
  summarise(segments=n(),umrs=sum(umr),valleys=sum(valley),dense=sum(dense_valley),
            canyon=sum(canyon),bp=sum(width),.groups="drop")
print(counts)
print(head(filter(regions,valley,!dense_valley) %>% select(chrom,start,end,max_gap,n,pmeth)))
saveRDS(regions,file.path(tables,"regions.rds"))
write_precise(counts,file.path(tables,"region_counts.tsv"))
write_precise(filter(regions,valley | canyon),file.path(tables,"long_low.tsv.gz"))
cat("Saved all region memberships and exclusions in",tables,"\n")
