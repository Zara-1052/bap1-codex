# 29_marker/section_29m09_transcript_boundaries.R
# Are other peaks near transcript starts or deeper inside the same region?
# Unit    A disjoint part of a reported RefSeq union, measured in mm10 bases.
# Inputs  29m04 symmetric peaks and regions, 29c01 curated transcript list,
#         GENCODE vM25 GTF and 04a chromosome lengths.
# Outputs 29_marker/tables/marker_parts.tsv.gz, marker_parts_sites.tsv.gz,
#         marker_parts_transcripts.tsv and boundary_locations.tsv.gz.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m09_transcript_boundaries.R

library(data.table)
setDTthreads(1L)
source("29_marker/peak_coverage.R")
out <- "29_marker/tables"
d <- fread(file.path(out,"marker_recovered.tsv.gz"),na.strings="NA")
peaks <- fread(file.path(out,"marker_same_threshold.bed.tsv.gz"))
curated <- readRDS("29_coding/tables/refseq_candidates.rds")$transcripts
sources <- fread("29_coding/tables/h3k27me1_sources.tsv")
gtf <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
sizes <- fread("04_reference/tables/sequence.tsv")
length_mm10 <- setNames(sizes$length,sizes$chrom)
radius <- 2000L
min_bp <- 1000L
parts <- c("promoter","terminal","interior")

# 29m09.1  Include all autosomal transcripts from either annotation ----
# The 03a coding filter would omit alternative or noncoding boundaries.
# GTF starts are one-based. RefSeq in 29c01 is already zero-based BED.
transcript_spans <- function(path) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  chunks <- list()
  repeat {
    lines <- readLines(stream,n=100000L)
    if (!length(lines)) break
    transcript <- lines[!startsWith(lines,"#") & grepl("\ttranscript\t",lines,fixed=TRUE)]
    if (!length(transcript)) next
    x <- fread(text=paste(transcript,collapse="\n"),sep="\t",header=FALSE,quote="",
               select=c(1,3,4,5,7),col.names=c("chrom","feature","start","end","strand"))
    chunks[[length(chunks)+1L]] <- x[chrom %in% autos & feature=="transcript",
                                   .(chrom,start=start-1L,end,strand)]
  }
  rbindlist(chunks)
}
gencode <- transcript_spans(gtf)
refseq <- curated[chrom %in% autos,.(chrom,start,end,strand)]
paths <- c(gtf,sources[label=="curated",path])
manifest <- data.table(path=paths,size=file.size(paths),sha=fingerprint(paths),
                       n_autosomal=c(nrow(gencode),nrow(refseq)))
stopifnot(manifest$sha[2]==sources[label=="curated",sha])
transcripts <- unique(rbind(refseq,gencode))
stopifnot(all(transcripts$strand %in% c("+","-")),all(transcripts$start>=0L),
          all(transcripts$start<transcripts$end),all(transcripts$end<=length_mm10[transcripts$chrom]))
transcripts[,tss:=fifelse(strand=="+",start,end-1L)]
transcripts[,tes:=fifelse(strand=="+",end-1L,start)]
cat(nrow(refseq),"RefSeq and",nrow(gencode),"vM25 transcripts,",
    nrow(transcripts),"unique combinations of interval and strand\n")
write_precise(manifest,file.path(out,"marker_parts_transcripts.tsv"))
write_precise(transcripts,file.path(out,"boundary_locations.tsv.gz"))

# 29m09.2  Cut each tested union at all changes of annotation ----
# A base at distance exactly 2,000 belongs to the neighborhood.
# Prioritize starts, then remaining ends, then all remaining sequence.
# Confirm the annotation independently at the LAST included base.
neighborhoods <- function(position,limit) {
  p <- sort(unique(position))
  data.table(pos=p,start=pmax(0L,p-radius),end=pmin(limit,p+radius+1L))
}
inside <- function(pos,x) findInterval(pos,x$start)>findInterval(pos,x$end)
nearby <- function(pos,sorted) {
  j <- findInterval(pos,sorted)
  pmin(abs(pos-sorted[pmax(1L,j)]),abs(pos-sorted[pmin(length(sorted),j+1L)]))<=radius
}
partition_chromosome <- function(chr) {
  x <- d[chrom==chr][order(start)]
  tx <- transcripts[chrom==chr]
  starts <- neighborhoods(tx$tss,length_mm10[chr])
  ends <- neighborhoods(tx$tes,length_mm10[chr])
  cuts <- sort(unique(c(starts$start,starts$end,ends$start,ends$end,x$start,x$end)))
  intervals <- data.table(start=head(cuts,-1L),end=tail(cuts,-1L))
  intervals <- intervals[inside(start,x)]
  index <- findInterval(intervals$start,x$start)
  stopifnot(all(intervals$end<=x$end[index]))
  intervals[,id:=x$id[index]]
  promoter <- inside(intervals$start,starts)
  terminal <- inside(intervals$start,ends)
  stopifnot(all(promoter==nearby(intervals$end-1L,starts$pos)),
            all(terminal==nearby(intervals$end-1L,ends$pos)))
  intervals[,area:=fifelse(promoter,"promoter",fifelse(terminal,"terminal","interior"))]
  # Ties at other transcript boundaries can introduce adjacent pieces
  # with the same label. Merge only within a parent and its chosen part.
  intervals[,piece:=cumsum(id!=shift(id,fill="") | area!=shift(area,fill="") |
                           start!=shift(end,fill= -1L))]
  merged <- intervals[,.(chrom=chr,start=start[1L],end=end[.N],id=id[1L],area=area[1L]),by=piece]
  merged[,piece:=NULL]
  merged
}
reck <- d[M25_gene=="Reck"]
example <- partition_chromosome(reck$chrom)
print(example[id==reck$id])
pieces <- rbindlist(lapply(sort(autos,method="radix"),partition_chromosome))
pieces[,bp:=end-start]
pieces[,block:=.I-1L]
stopifnot(all(touching(pieces,pieces)==1L),all(touching(pieces,d)==1L))
write_precise(pieces,file.path(out,"marker_parts.tsv.gz"))

# 29m09.3  Sum covered bases and possible bases separately ----
# Covered_loci needs the segment's width, not the full parent width.
# Each parent's three measurements must recover its 29m04 coverage.
pieces[,gene_bp:=bp]
sum_parts <- function(values) {
  totals <- dcast(data.table(id=pieces$id,area=pieces$area,value=values),
                  id~area,value.var="value",fun.aggregate=sum,fill=0L)
  totals[match(d$id,id),..parts]
}
sites <- d[,.(id,chrom,start,end,M25_gene,class,gene_bp,both_unique,hidden,gc,cg,ln_bp,
              ln_transcripts,coding,both_multi,two_strands,unresolved,Conc_ctrl)]
widths <- sum_parts(pieces$bp)
stopifnot(all(rowSums(widths)==d$gene_bp))
sites[,(paste0(parts,"_bp")):=widths]
for (assay in c("adult","ac","ub")) for (gt in genotypes) {
  name <- paste(assay,gt,sep="_")
  panel <- peaks[mark==assay & group==gt]
  coverage <- covered_loci(pieces,panel,name)
  local <- sum_parts(coverage[[paste0(name,"_bp")]])
  stopifnot(all(rowSums(local)==d[[paste0("same_",name,"_bp")]]))
  sites[,(paste(name,parts,sep="_")):=local]
}

# 29m09.4  Restrict positional comparisons to measurable promoters and interiors ----
# Keep the short or boundary-dense regions in the saved table. Their
# omission can change an average even with identical per-base coverage.
sites[,eligible:=promoter_bp>=min_bp & interior_bp>=min_bp]
print(sites[,.(total=.N,eligible=sum(eligible),span=median(gene_bp),
               promoter=median(promoter_bp),interior=median(interior_bp)),by=class])
write_precise(sites,file.path(out,"marker_parts_sites.tsv.gz"))
cat("Saved",nrow(pieces),"pieces and",nrow(sites),"parent regions in",out,"\n")
