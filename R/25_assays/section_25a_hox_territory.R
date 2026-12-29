# 25_assays/section_25a_hox_territory.R
# What fraction of the readable genome is in the four Hox clusters?
# Unit: a 50 bp autosomal bin. Keep the exact gene boundaries alongside it.
# Inputs: 22a class and overlay labels, laboratory reference lengths,
# assembly gaps and GENCODE vM25 gene spans.
# Outputs: tables/hox_clusters.tsv, territory.tsv, cells.tsv, and bin codes.
# Working directory: research/R
# Rscript 25_assays/section_25a_hox_territory.R

library(data.table)
setDTthreads(1L)
source("22_ubiquitin/bin_annotations.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
out <- "25_assays/tables"
dir.create(file.path(out,"masks"),recursive=TRUE,showWarnings=FALSE)
labels <- "22_ubiquitin/tables/labels"
genes_bed <- file.path(repos,"mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
annotation <- "/data2/rs_256/workdir/Func_annotation_v2"
epi <- file.path(annotation,"subtracted_bedfiles/consensus/Epi")
sizes <- fread("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai",header=FALSE)
gaps <- read_bed(file.path(annotation,"mm10_gaps.bed"))
padding <- 10000L

# 25a.1  Compare a single span per cluster with the union around genes ----
# Hoxb13 is separated from Hoxb9. Including the gap tests whether the
# result depends on territory outside each gene's 10 kb neighborhood.
genes <- read_gene_spans(genes_bed)
hox <- genes[grepl("^Hox[abcd][0-9]+$",name)]
hox[,cluster:=substr(name,4L,4L)]
stopifnot(all(hox[,uniqueN(chrom),by=cluster]$V1==1L),!anyDuplicated(hox$name))
regions <- hox[,.(chrom=chrom[1L],start=min(start),end=max(end),
                  n_genes=.N,genes=paste(sort(name),collapse=",")),by=cluster][order(cluster)]
regions[,c("start10","end10"):=list(start-padding,end+padding)]
print(regions)
fwrite(regions,file.path(out,"hox_clusters.tsv"),sep="\t")
fwrite(hox,file.path(out,"hox_genes.tsv"),sep="\t")

# 25a.2  Independently build the review's reversed class convention ----
# The review padded the union of control peaks before assigning the
# 5 kb flanks and used the actual width of the terminal bin for 50%
# readability. Compare bin for bin to the map used in chapter 22.
read_control <- function(label) read_bed(file.path(epi,paste0(label,"_ctrl.bed")))
me3 <- read_control("K27me3")
ub <- read_control("K119ub")
active <- rbindlist(lapply(c("K27ac","K4me3","ATAC"),read_control))
core <- rbind(ub,active,me3)
territories <- cell_counts <- list()
for (chr in mouse_autosomes) {
  x <- readRDS(file.path(labels,paste0(chr,".rds")))
  n <- length(x$lab)
  size <- sizes[V1==chr,V2]
  bp <- rep(50L,n)
  bp[n] <- size-50L*(n-1L)
  # The stored fraction uses 50 as denominator even at chromosome ends.
  nonN <- round(x$rf*50)
  read <- 2L*nonN >= bp & !overlap_bins(gaps[chrom==chr],n)
  m <- overlap_bins(me3[chrom==chr],n)
  a <- overlap_bins(active[chrom==chr],n)
  u <- overlap_bins(ub[chrom==chr],n)
  near <- overlap_bins(core[chrom==chr,.(start=pmax(start-5000L,0L),end=end+5000L)],n)
  genic <- overlap_bins(genes[chrom==chr],n)
  reverse_label <- fcase(!read,0L,m & !a,1L,m & a,2L,a,3L,u,4L,near,5L,genic,6L,default=7L)
  if (!identical(7L-reverse_label,x$lab)) {
    bad <- which(7L-reverse_label!=x$lab)[1L]
    print(data.table(chr,bad,previous=x$lab[bad],review=reverse_label[bad]))
    stop("Class maps disagree")
  }
  # Only readable bins count toward either Hox denominator.
  span <- overlap_bins(regions[chrom==chr,.(start=start10,end=end10)],n) & read
  union <- overlap_bins(hox[chrom==chr,.(start=start-padding,end=end+padding)],n) & read
  stopifnot(all(!union | span))
  category <- tabulate(x$lab+1L,nbins=8L)
  territories[[chr]] <- cbind(data.table(chrom=chr,length=size,bins=n,readable_bins=sum(read),nonN_bp=sum(nonN)),
      as.data.table(as.list(setNames(category,class_names))),hox_span_bins=sum(span),hox_gene_bins=sum(union))
  cell <- 4L*x$lab+x$ovl
  cell_counts[[chr]] <- tabulate(cell+1L,nbins=32L)
  # Store one integer per bin. Codes 0:31 give class and overlay. Adding
  # 32 marks a span and adding 64 marks a gene neighborhood as well.
  code <- cell + 32L*span + 64L*union
  saveRDS(as.raw(code),file.path(out,"masks",paste0(chr,".rds")))
  cat(chr,n,"bins checked,",sum(span),"Hox span bins\n")
}
territory <- rbindlist(territories)
totals <- territory[,c(list(chrom="autosomes"),lapply(.SD,sum)),.SDcols=names(territory)[-1]]
territory <- rbind(territory,totals)
cells <- data.table(class=rep(class_names,each=4L),overlay=rep(overlay_names,8L),
                    bins=Reduce("+",cell_counts),hox_readable_bins=totals$hox_span_bins,
                    readable_bins=totals$readable_bins)
print(totals)
print(cells[class=="active"])
fwrite(territory,file.path(out,"territory.tsv"),sep="\t")
fwrite(cells,file.path(out,"cells.tsv"),sep="\t")
cat("Saved binned and exact Hox territories in",out,"\n")
