# 29_normal_reference/section_29no22_retained_pairs.R
# Do retained fragments account for the reported autosomal depth of the external comparison?
# Unit    one ordered, properly paired autosomal interval before any read-quality threshold
# Inputs  29no20–21, retained public H3K27me1 Parquets, 29c09 library metadata
# Outputs run depth and median span, archive and partition reconciliation, quality and strand totals
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no22_retained_pairs.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_normal_reference/tables/alignment"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- fread("29_coding/tables/parmar_libraries.tsv",integer64="double")
study <- "../investigations/polycomb"
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/parmar")
source("shared/formats.R")
source("29_coding/gene_regions.R")
reference <- fread(file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa.fai"),
                   header=FALSE,select=1:2)
sizes <- reference$V2[match(paste0("chr",1:19),reference$V1)]
receipts <- fread(file.path(out,"archive_receipts.tsv"),integer64="double")
trims <- fread(file.path(out,"trimming.tsv"))
mapped <- fread(file.path(out,"alignment_metrics.tsv"))

# 29no22.1  Verify the assembly before counting eligible reads ----
# Each autosomal record retains both orientations, the smaller of
# the two MAPQ values and the full span. The archive sort resolves
# repeated ends first by mapping quality, then by read 1 orientation.
profiles <- integrity <- quality <- list()
for (i in seq_len(nrow(samples))) {
  sample <- samples[i]
  id <- sample$accession
  previous <- mapped[run==id]
  path <- file.path(input,paste0(id,".parquet"))
  pairs <- as.data.table(read_parquet(path))
  stopifnot(identical(names(pairs),c("ch","left","span","mapq","fwd_r1")),
     nrow(pairs)==previous$autosomes,all(pairs$ch %in% 1:19),all(pairs$left>=0L & pairs$span>0L),
     all(pairs$fwd_r1 %in% 0:1),all(pairs$left+pairs$span<=sizes[pairs$ch]))
  # Check adjacent keys without duplicating a run in memory.
  block_size <- 500000L
  for (first in seq.int(1L,nrow(pairs),by=block_size)) {
    x <- pairs[max(1L,first-1L):min(first+block_size-1L,nrow(pairs))]
    before <- x[seq_len(nrow(x)-1L)]
    after <- x[-1L]
    tied <- rep(TRUE,nrow(before))
    for (key in names(x)) {
      broken <- tied & after[[key]]<before[[key]]
      if (any(broken)) stop(id," sort order at index ",first+which(broken)[1L]-1L)
      tied <- tied & after[[key]]==before[[key]]
    }
  }
  pass <- sum(pairs$mapq>=30L)
  stopifnot(pass==previous$mapq30)
  if (i==1L) print(head(pairs))
  counts <- pairs[,.(total=.N,q30=sum(mapq>=30L)),by=.(ch,fwd_r1)]
  quality[[id]] <- counts

  # 29no22.2  Keep recorded aligner-level metrics separate ----
  # Nonautosomal alignments and rejected pairs cannot be determined
  # from the filtered Parquet. Their totals come from the stage logs.
  values <- data.table(accession=id,label=sample$label,age=sample$stage,rep=sample$rep,
      source_md5=sample$md5,input_pairs=sample$reads,sha=fingerprint(path),bytes=file.size(path),
      median_span=as.numeric(median(pairs$span)),all_pairs=previous$all_pairs,proper=previous$proper,
      autosomes=nrow(pairs),mapq30=pass,sex_x=previous$sex_x,sex_y=previous$sex_y,
      disagree_tlen=previous$disagree_tlen)
  profiles[[id]] <- values
  bounds <- trims[run==id]
  archive <- receipts[run==id]
  integrity[[id]] <- data.table(run=id,age=sample$stage,rep=sample$rep,raw=max(bounds$end),
         selected=sum(bounds$spots),post_trim=sum(bounds$pairs),intervals=nrow(bounds),alignments=sum(bounds$parts),
         passing=pass,archive_bytes=archive$archive_bytes,md5=archive$md5,validation_log=archive$validation_log,
         path=path,rows=nrow(pairs),sha256=values$sha)
  cat(id,nrow(pairs),"autosomal fragments,",pass,"passing MAPQ 30\n")
  rm(pairs)
  gc()
}
summary <- rbindlist(profiles)
print(summary[,.(input=sum(input_pairs),survive=sum(all_pairs),autosomal=sum(autosomes),passing=sum(mapq30))])
write_precise(summary,file.path(out,"parmar_complete.tsv"))
write_precise(rbindlist(integrity),file.path(out,"parmar_integrity.tsv"))
write_precise(rbindlist(quality,idcol="run"),file.path(out,"strand_quality.tsv"))
cat("Saved ordered-pair summaries in",out,"\n")
