# 29_within_rna/section_29r06_competing_annotation.R
# Could a transcript missing from the original annotation explain opposite-strand reads?
# Unit    Any usable intron fragment in a chromatin block, then the block itself.
# Inputs  29r01 introns, full vM25 GTF, 29m09 starts from RefSeq and vM25,
#         04a chromosome lengths and 29c22 peaks in either genotype.
# Outputs 29_within_rna/tables/within_rna_annotation.tsv.gz and segment_flags.tsv.gz.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r06_competing_annotation.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_within_rna/tables"
pieces <- fread(file.path(out,"within_rna_parts.tsv.gz"))[block>=0L]
blocks <- fread(file.path(out,"within_rna_blocks.tsv.gz"))
peaks <- fread("29_coding/tables/within_influence_peaks.tsv.gz")
annotation <- fread("29_marker/tables/marker_parts_transcripts.tsv")
starts <- fread("29_marker/tables/boundary_locations.tsv.gz")
gtf <- annotation[grepl("gtf.gz$",path),path]
sizes <- fread("04_reference/tables/sequence.tsv")
lengths <- setNames(sizes$length,sizes$chrom)
exon_buffer <- 100L
radius <- 2000L
stopifnot(length(gtf)==1L,all(fingerprint(annotation$path)==annotation$sha),
          identical(peaks$block,blocks$block),identical(peaks$id,blocks$id))
index <- match(pieces$block,blocks$block)
stopifnot(!anyNA(index),identical(blocks$id[index],pieces$id))

# 29r06.1  Reopen the complete gene catalog ----
# We need genes of every biotype and strand. An antisense gene
# omitted from a coding-only table could still generate an RNA pair.
# Convert GTF starts to zero-based where the features are read.
updated_regions <- function(path) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  values <- list()
  repeat {
    lines <- readLines(stream,n=75000L)
    if (!length(lines)) break
    use <- !startsWith(lines,"#") & grepl("\t(gene|exon|transcript)\t",lines)
    if (!any(use)) next
    fields <- fread(text=paste(lines[use],collapse="\n"),sep="\t",quote="",header=FALSE,
           select=c(1,3,4,5,7),col.names=c("chrom","feature","start","end","strand"))
    values[[length(values)+1L]] <- fields[chrom %in% autos &
          feature %in% c("gene","exon","transcript"),.(chrom,feature,start=start-1L,end,strand)]
  }
  rbindlist(values)
}
features <- updated_regions(gtf)
stopifnot(all(features$start<features$end),all(features$strand %in% c("+","-")),
          features[feature=="transcript",.N]==annotation[path==gtf,n_autosomal])
genes <- features[feature=="gene"]
exons <- unique(features[feature=="exon",.(chrom,start=pmax(0L,start-exon_buffer),
                                            end=pmin(lengths[chrom],end+exon_buffer))])
tss <- unique(starts[,.(chrom,tss)])
near <- tss[,.(chrom,start=pmax(0L,tss-radius),end=pmin(lengths[chrom],tss+radius+1L))]
print(features[,.N,by=feature])

# 29r06.2  Test each individual segment before grouping ----
# The gene test requires the opposite strand. The buffered exon and
# transcript-start tests are strand independent. A single intersecting
# base excludes the whole block in the corresponding sensitivity.
pieces[,opposite_annotation:=FALSE]
for (side in c("+","-")) {
  query <- pieces[strand==side]
  others <- genes[strand!=side]
  pieces[strand==side,opposite_annotation:=touching(query,others)>0L]
}
pieces[,exon:=touching(pieces,exons)>0L]
pieces[,near_start:=touching(pieces,near)>0L]
print(head(pieces[opposite_annotation==TRUE,.(label,chrom,start,end,strand,exon,near_start)]))
write_precise(pieces,file.path(out,"segment_flags.tsv.gz"))

# 29r06.3  Keep the annotation and peak filters distinct ----
# The additional chromatin exclusions use the full measured block
# fragments from 29c22, including usable sequence outside strict introns.
result <- blocks[,.(id,name,chrom,block,strand)]
for (flag in c("opposite_annotation","exon","near_start"))
  result[,(flag):=tabulate(index[pieces[[flag]]],nrow(result))>0L]
result[,ac_peak:=peaks$ac_ever]
result[,me3_peak:=peaks$adult_ever]
result[,ub_peak:=peaks$ub_ever]
result[,noncoding_check:=opposite_annotation | exon | near_start]
print(colSums(result[,6:12]))
write_precise(result,file.path(out,"within_rna_annotation.tsv.gz"))
cat("Saved all segment decisions and",nrow(result),"block flags in",out,"\n")
