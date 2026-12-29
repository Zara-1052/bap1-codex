# 63_chromatin_identity/section_63m4_atac_markers.R
# Could a lane, sex or cell-composition difference explain ATAC_mut1?
# Unit    One library's read-one count at Atoh1, chrY and each marker promoter.
# Inputs  63a–c BAMs, GENCODE vM25 gene starts and 66's pUC19 junction evidence.
# Outputs 63_chromatin_identity/tables/atac_* tables and marker_tss.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63m4_atac_markers.R

suppressPackageStartupMessages(library(Rsamtools))
source("shared/precision.R")
source("63_chromatin_identity/bap1_fragments.R")
out <- "63_chromatin_identity/tables"
gtf <- Sys.getenv("BAP1_GTF25","/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
libraries <- read.delim(file.path(out,"libraries.tsv"))
bams <- subset(libraries,source=="bam" & mark=="ATAC")
counts <- read.delim(file.path(out,"bam_counts.tsv"))
puc <- subset(read.delim("66_noncg/tables/puc19_summary.tsv"),assay=="ATAC")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
markers <- c("Neurod1","Pax6","Car8","Calb1","Actb","Gapdh","Pcp2","Cbln1","Zic1","Cx3cr1",
             "Gabra6","Gfap","Rbfox3","Cbln3","Slc1a3","Olig2","Aqp4","Mbp","Hprt","Plp1")

# 1. Use the annotated gene boundary, including both ends of the
# 1-based TSS ±1 kb query. Inspect the marker selection before counting.
marker_starts <- function(path,names) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  pattern <- paste0('gene_name "(',paste(names,collapse="|"),')"')
  found <- character()
  repeat {
    lines <- readLines(stream,n=100000L)
    if (!length(lines)) break
    genes <- grep("^chr[0-9X]+\t[^\t]+\tgene\t",lines,value=TRUE)
    found <- c(found,grep(pattern,genes,value=TRUE))
  }
  fields <- t(vapply(strsplit(found,"\t",fixed=TRUE),function(x) x[c(1,4,5,7,9)],character(5)))
  label <- sub('.*gene_name "([^"]+)".*',"\\1",fields[,5])
  data.frame(gene=label,chrom=fields[,1],
             tss=ifelse(fields[,4]=="+",as.integer(fields[,2]),as.integer(fields[,3])))
}
starts <- marker_starts(gtf,markers)
stopifnot(setequal(starts$gene,markers),!anyDuplicated(starts$gene))
starts <- starts[match(markers,starts$gene),]
print(starts)
write_precise(starts,file.path(out,"marker_tss.tsv"))

# 2. Distinguish read-one overlap from the proper-pair midpoints
# used for Bap1. No proper-pair requirement enters this review.
read_one <- function(path,chr,left,right) {
  x <- scan_interval(path,chr,left,right,c("flag","mapq"))
  sum(usable_read(x) & bitwAnd(x$flag,64L)>0L)
}
marker_reads <- function(row) {
  bam <- row$path
  sizes <- scanBamHeader(bam)[[1]]$targets
  header <- system2("samtools",c("view","-H",bam),stdout=TRUE)
  ids <- head(scan_interval(bam,"chr1",0L,min(50000000L,sizes["chr1"]),"qname")$qname,200000L)
  if (length(ids)!=200000L) stop("Incomplete lane sample for ",row$library)
  lanes <- table(sub("^[^:]+:[^:]+:([^:]+:[^:]+):.*","\\1",ids))
  lane <- data.frame(library=row$library,lane=names(lanes),reads=as.vector(lanes))
  # The verifier's samtools arguments were 1-based and inclusive.
  atoh1 <- read_one(bam,"chr6",64725000L,64735000L)
  bg <- read_one(bam,"chr6",63725000L,64725000L)+read_one(bam,"chr6",64735000L,65735000L)
  y <- read_one(bam,"chrY",700000L,1400000L)
  denominator <- read_one(bam,"chr19",0L,sizes["chr19"])
  marker <- data.frame(library=row$library,atoh1_in=atoh1,atoh1_bg=bg,atoh1_ratio=200*atoh1/bg,
                       chrY_0.7_1.4=y,chr19=denominator,chrY_per_chr19_x1e4=y/denominator*1e4)
  values <- vapply(seq_len(nrow(starts)),function(i)
    read_one(bam,starts$chrom[i],starts$tss[i]-1001L,starts$tss[i]+1000L),0)
  names(values) <- markers
  cat(row$library,"read-one count on chr19",denominator,"Atoh1 ratio",marker$atoh1_ratio,"\n")
  list(marker=marker,lane=lane,raw=data.frame(library=row$library,t(values)),
       rate=data.frame(library=row$library,t(values/denominator*1e6)),
       header=grep("^@PG",header,value=TRUE))
}
calculation <- parallel::mclapply(seq_len(nrow(bams)),function(i) marker_reads(bams[i,]),mc.cores=workers)
bad <- which(!vapply(calculation,is.list,TRUE))
if (length(bad)) stop(bams$library[bad[1]]," ",calculation[[bad[1]]])
combine <- function(field) do.call(rbind,lapply(calculation,"[[",field))
signal <- combine("marker")
composition <- combine("rate")
lane <- combine("lane")
lane <- merge(lane,counts[c("library","idx_mapped","chrX_frac","chrY_frac")],by="library",sort=FALSE)
write_precise(lane,file.path(out,"atac_lanes.tsv"))
write_precise(signal,file.path(out,"atac_markers.tsv"))
write_precise(combine("raw"),file.path(out,"atac_marker_reads.tsv"))
write_precise(composition,file.path(out,"atac_composition.tsv"))
headers <- unlist(lapply(seq_along(calculation),function(i)
  c(paste("==",bams$library[i],bams$path[i]),calculation[[i]]$header)))
writeLines(headers,file.path(out,"atac_headers.txt"))

# 3. A promoter comparison is descriptive. A low transgene signal
# reflects both DNA abundance and accessibility in ATAC.
index <- composition$library=="ATAC_mut1"
ranges <- data.frame(gene=markers,mut1=unlist(composition[index,markers]),
                     low=vapply(composition[!index,markers],min,0),
                     high=vapply(composition[!index,markers],max,0),row.names=NULL)
ranges$inside <- with(ranges,mut1>=low & mut1<=high)
print(ranges)
write_precise(ranges,file.path(out,"atac_ranges.tsv"))
puc$set <- ifelse(puc$sample=="ATACmut1","mut1",ifelse(puc$genotype=="ctrl","controls","mut2-6"))
totals <- aggregate(cbind(junction20,pairs)~set,puc,sum)
totals$per_million <- totals$junction20/totals$pairs*1e6
print(totals)
write_precise(totals,file.path(out,"atac_junctions.tsv"))
cat(nrow(signal),"ATAC libraries and",length(markers),"promoters saved in",out,"\n")
