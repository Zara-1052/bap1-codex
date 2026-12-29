# 29_coding/section_29c08_blocks.R
# Which 25 kb portions of long genes can be compared within the same gene?
# Unit    An oriented block and each non-overlapping fragment of its usable genomic span.
# Inputs  29c05–07 coding spans, 27f hard mask, 02b H3K36me2 grids and mm10 FASTA.
# Outputs 29_coding/tables/me1_blocks_ all blocks, admitted positions, component parts and sample support.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c08_blocks.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("27_esc/window_features.R")
out <- "29_coding/tables"
genes <- fread(file.path(out,"coding_genes.tsv.gz"),na.strings="NA")[eligible & gene_bp>=100000L]
pieces <- fread(file.path(out,"coding_segments.tsv.gz"))[scope=="coding" & id %in% genes$id]
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
metadata <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
k36 <- paste0("adult_k36me2_",rep(c("ctrl","mut"),each=6L),"_main_",1:6)
stopifnot(all(k36 %in% metadata$track),!anyDuplicated(genes$id),all(touching(pieces,pieces)==1L))
unit <- 25000L

# 29c08.1  Count from the transcription start on either strand ----
# The original analysis retained only complete blocks, numbering
# them before any exclusions. A gene can have no eligible interiors.
# Block IDs begin at zero. Ordinals begin at one in each gene.
replicate_row <- rep(seq_len(nrow(genes)),genes$gene_bp%/%unit)
windows <- genes[replicate_row,.(id,name,chrom,strand,start,end,gene_bp,retained_bp,expressed,in_701)]
windows[,ordinal:=seq_len(.N),by=id]
windows[,n_full:=gene_bp%/%unit]
windows[,internal:=ordinal>1L & ordinal<n_full]
windows[,midpoint:=(ordinal-.5)*unit/gene_bp]
left <- with(windows,ifelse(strand=="+",start+(ordinal-1L)*unit,end-ordinal*unit))
stopifnot(all(left>=windows$start & left+unit<=windows$end))
windows[,start:=left]
windows[,end:=left+unit]
windows[,block:=.I-1L]
print(head(windows[name=="Xkr4",.(chrom,strand,ordinal,start,end,block,midpoint)]))

# 29c08.2  Intersect with the parts remaining after all exclusions ----
# At least 20,000 bases must survive. Retain every contributing
# interval, so a gap or shared gene body never contributes signal.
hits <- matches(windows,pieces)
i <- hits$i
j <- hits$j
stopifnot(all(windows$id[i]==pieces$id[j]))
intersections <- data.table(chrom=windows$chrom[i],start=pmax(windows$start[i],pieces$start[j]),
  end=pmin(windows$end[i],pieces$end[j]),block=windows$block[i],id=windows$id[i])
intersections[,bp:=end-start]
stopifnot(all(touching(intersections,intersections)==1L),all(intersections$bp>0L))
widths <- intersections[,.(bp=sum(bp)),by=block]
windows[,bp:=fcoalesce(widths$bp[match(block,widths$block)],0L)]
windows[,eligible:=bp>=.8*unit]
stopifnot(all(windows$bp<=unit))
stats <- list()
for (panel in c("all","expressed")) {
  u <- if (panel=="all") windows else windows[expressed==TRUE]
  tests <- list(complete=u$eligible,entire=u$bp==unit,internal=u$eligible & u$internal)
  for (area in names(tests)) {
    select <- tests[[area]]
    n <- table(u$id[select])
    stats[[length(stats)+1L]] <- data.table(panel,area,n_genes=uniqueN(u$id),
        n_intervals=nrow(u),n_retained=sum(select),one=length(n),two=sum(n>=2L),three=sum(n>=3L))
  }
}
print(rbindlist(stats))
write_precise(rbindlist(stats),file.path(out,"me1_blocks_support.tsv"))
write_precise(windows,file.path(out,"me1_blocks_all.tsv.gz"))
positions <- windows[eligible==TRUE]
parts <- intersections[block %in% positions$block]
write_precise(parts,file.path(out,"me1_blocks_parts.tsv.gz"))

# 29c08.3  Measure the exact usable bases before combining parts ----
# Count a CpG if its cytosine lies inside, allowing a final guanine
# immediately outside. Only bases inside enter the GC or N fractions.
# Hidden bases are additional Ns in the laboratory index relative to
# the full reference, reconstructed independently in 27f.
measurements <- list()
for (chr in autos) {
  indices <- which(parts$chrom==chr)
  p <- parts[indices]
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(p$start+1L,p$end+1L))
  extended <- Rsamtools::scanFa(fasta,param=region)
  actual <- Biostrings::subseq(extended,start=1L,width=p$bp)
  mask <- readRDS(file.path("27_esc/tables/regions/hidden",paste0(chr,".rds")))
  m <- data.table(index=indices,GC=as.integer(Biostrings::letterFrequency(actual,"CG")),
                  CG=Biostrings::vcountPattern("CG",extended,fixed=TRUE),
                  unresolved=as.integer(Biostrings::letterFrequency(actual,"N")),
                  hidden=hidden_bases(mask,p$start,p$end))
  for (track in k36) {
    signal <- read_track(chr,track,bins)
    area <- signal_mean(signal,p$start,p$end)*p$bp
    # Recheck one interval directly with partial boundary bins.
    row <- nrow(p)%/%2L+1L
    a <- p$start[row]
    b <- p$end[row]
    grid <- seq.int(a%/%50L,(b-1L)%/%50L)
    exact <- sum(signal[grid+1L]*(pmin(b,50L*(grid+1L))-pmax(a,50L*grid)))
    stopifnot(abs(exact-area[row])<=1e-5+5e-6*abs(exact))
    m[,(track):=area]
  }
  measurements[[chr]] <- m
  cat(chr,nrow(m),"usable segments\n")
}

# 29c08.4  Compare sample log means at the same locations ----
# Include all six H3K36me2 pairs here, including sensitivity pair 4.
# A sample's signal is the base-weighted average over parts, before
# adding one and taking the logarithm. Sex-balanced splits come next.
data <- rbindlist(measurements)
setorder(data,index)
stopifnot(identical(data$index,seq_len(nrow(parts))))
data[,block:=parts$block]
data[,bp:=parts$bp]
fields <- c("GC","CG","unresolved","hidden",k36)
totals <- data[,c(list(bp=sum(bp)),lapply(.SD,sum)),by=block,.SDcols=fields]
totals <- totals[match(positions$block,block)]
stopifnot(all(totals$bp==positions$bp))
for (field in fields) positions[,(field):=totals[[field]]/positions$bp]
log_signal <- log2(1+as.matrix(positions[,..k36]))
positions[,k36me2_change:=rowMeans(log_signal[,7:12])-rowMeans(log_signal[,1:6])]
stopifnot(all(positions$hidden+positions$unresolved<=1+1e-8),all(is.finite(log_signal)))
write_precise(positions,file.path(out,"me1_blocks_positions.tsv.gz"))
saveRDS(data,file.path(out,"block_areas.rds"))
cat("Saved",nrow(positions),"positions and",nrow(parts),"pieces in",out,"\n")
