# 25_assays/section_25i1_direction.R
# Is a forward read 1 the same observation as a positive template length?
# Unit: one proper paired autosomal template in the 32 lab preparations.
# Inputs: regenerated 20b paired records in BAP1_PAIR_DIR, 25a masks and
# 25d library identities.
# Outputs: tables/direction/ per-library strand by TLEN cross-tabs and
# the counts omitted from the historical positive-only branch.
# Working directory: research/R
# Rscript 25_assays/section_25i1_direction.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
out <- file.path(assay_root,"direction")
dir.create(out,showWarnings=FALSE)
registry <- fread("25_assays/tables/library_key.tsv")[input=="lab_bam"]
regions <- fread("25_assays/tables/hox_clusters.tsv")
masks <- lapply(mouse_autosomes,function(chr)
  readRDS(file.path(assay_root,"masks",paste0(chr,".rds"))))
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(focus)) registry <- registry[library %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(registry)>0L)
breaks <- c(0L,50L,100L,150L,200L,300L,65535L)

# 25i1.1  Stratify raw templates before collapsing repeated endpoints ----
# The signs of TLEN identify the aligner's two ends. Strand flags report
# the mapped orientation. Overlapping alignments can separate these rules.
for (i in seq_len(nrow(registry))) {
  sample <- registry$library[i]
  d <- as.data.table(read_parquet(file.path(pairs,paste0(sample,".parquet"))))
  stopifnot(all(d$span>0L),max(d$span)<65535L)
  layers <- d[,.(pairs=.N,q30_read1=sum(q1>=30L),q30_both=sum(mapq>=30L)),
              by=.(forward=fwd_r1,positive=tlen_pos,
                   span_bin=findInterval(span,breaks))]
  layers[,c("start","end"):=list(breaks[span_bin],breaks[span_bin+1L])]
  cat(format(Sys.time()),sample,layers[forward!=positive,sum(pairs)],"disagreements\n")

  # 25i1.2  Explicitly measure the excluded sign ----
  # Repeated records can have different TLEN signs, so do not recover
  # this side by subtracting unique positive counts from full depth.
  negative <- d[tlen_pos==0L & q1>=30L]
  setorder(negative,ch,left,span)
  pieces <- split(seq_len(nrow(negative)),negative$ch)
  counts <- list()
  for (j in 1:19) {
    chr <- mouse_autosomes[j]
    f <- negative[pieces[[as.character(j)]]]
    keep <- c(TRUE,diff(f$left)!=0L | diff(f$span)!=0L)
    mid <- f$left[keep]+f$span[keep]%/%2L
    code <- as.integer(masks[[j]][mid%/%50L+1L])%%32L
    reg <- regions[chrom==chr]
    hox <- if (nrow(reg)) sum(mid>=reg$start10 & mid<reg$end10 & code<28L) else 0L
    counts[[chr]] <- c(tabulate(code+1L,32L),hox)
  }
  totals <- Reduce("+",counts)
  names(totals) <- c(paste(rep(class_names,each=4L),rep(overlay_names,8L),sep="__"),"n_hox")
  result <- list(table=cbind(library=sample,layers),negative=totals)
  saveRDS(result,file.path(out,paste0(sample,".rds")))
  rm(d,negative,pieces)
  gc()
}
cat("Saved raw direction by length and unique negative TLEN counts in",out,"\n")
