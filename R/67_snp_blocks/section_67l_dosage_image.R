# 67_snp_blocks/section_67l_dosage_image.R
# Does non-B6 dosage appear as isolated windows or long blocks shared among libraries?
# Unit    One 1 Mb window and library, shown even where no reliable call exists.
# Inputs  67b libraries, 67g2 reconstructed windows, 67h depth-qualified dosage.
# Outputs 67_snp_blocks/tables/{dosage_image.tsv.gz,chromosome_offsets.tsv,dosage_order.tsv}.
#         67_snp_blocks/figures/dosage_heatmap.pdf and dosage_heatmap.png.
# From research/R run   Rscript 67_snp_blocks/section_67l_dosage_image.R

suppressPackageStartupMessages(library(ggplot2))
source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
figures <- Sys.getenv("SNP_FIGURES","67_snp_blocks/figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
windows <- read.delim(Sys.getenv("SNP_DOSAGE","67_snp_blocks/from_scores/dosage_paths.tsv.gz"))
ancestry <- readRDS(file.path(out,"library_windows.rds"))
assays <- c("H2AK119ub","H3K27ac","H3K27me3","H3K27me1","ATAC","RING1B","RNA","DevWT_H2AK119ub")
chromosomes <- paste0("chr",c(1:19,"X"))
data.table::setDTthreads(1L)

# 1. The source used the last observed window on each chromosome to
# set the panel width. This choice includes unobserved interior Mb
# but does not draw the unmeasured tail beyond the last interval.
lengths <- tapply(windows$mb,windows$chrom,max)[chromosomes]+1L
offsets <- data.frame(chrom=chromosomes,length=as.integer(lengths),
                      first=as.integer(cumsum(lengths)-lengths))
offsets$mid <- offsets$first+offsets$length/2
offsets$marker <- NA_real_
offsets$marker[offsets$chrom=="chr8"] <- 49.7
offsets$marker[offsets$chrom=="chr14"] <- 31.25
print(offsets)
stopifnot(!anyNA(offsets$length))
write_precise(offsets,file.path(out,"chromosome_offsets.tsv"))

# 2. Place samples by assay and genotype, then collection date.
# Genetic fingerprinting has linked some rows to the same animal.
# Retain one row per library to show differences in assay coverage.
order_rows <- with(libraries,order(match(assay,assays),genotype,collection_date,lib,method="radix"))
series <- libraries[order_rows,c("lib","assay","genotype","collection_date")]
series <- series[series$lib %in% windows$lib,]
series$label <- paste0(series$lib,"  (",series$genotype,")")
series$row <- seq_len(nrow(series))
write_precise(series,file.path(out,"dosage_order.tsv"))
print(head(series))

# 3. Use the 67h measurement mask. A white square can mean that the
# interval was absent or had insufficient depth. Keep both counts.
n <- sum(offsets$length)
position <- function(x) offsets$first[match(x$chrom,offsets$chrom)]+x$mb+1L
present <- matrix(FALSE,nrow=nrow(series),ncol=n,dimnames=list(series$lib,NULL))
present[cbind(match(windows$lib,series$lib),position(windows))] <- TRUE
dose <- matrix(NA_integer_,nrow=nrow(series),ncol=n,dimnames=list(series$lib,NULL))
dose[,position(ancestry$keys)] <- t(ancestry$dose[,series$lib])
print(table(present,is.na(dose)))
cells <- data.frame(lib=rep(series$lib,n),row=rep(series$row,n),x=rep(0:(n-1L),each=nrow(series)),
  present=as.vector(present),dose=as.vector(dose))
stopifnot(!any(!cells$present & !is.na(cells$dose)))
write_precise(cells,file.path(out,"dosage_image.tsv.gz"))

# 4. Show all missing cells in white. The red lines locate the
# Math1-Cre insertion and Bap1. A heterozygous call elsewhere need
# not mark the same chromosome of origin as the insertion.
markers <- subset(offsets,!is.na(marker))
d <- ggplot(cells,aes(x=x,y=row,fill=factor(dose))) +
  geom_raster(interpolate=FALSE) +
  geom_vline(xintercept=offsets$first-.5,linewidth=.17,colour="#666666") +
  geom_vline(xintercept=markers$first+markers$marker,linetype="dotted",linewidth=.38,colour="#d0021b") +
  scale_fill_manual(name="Copies",values=c("0"="#e6e6e6","1"="#519ced","2"="#0e3d7e"),
    na.value="#ffffff",breaks=c("0","1","2"),labels=c("0  B6","1  Heterozygous","2  Homozygous")) +
  scale_x_continuous(breaks=offsets$mid,labels=sub("chr","",offsets$chrom),expand=c(0,0)) +
  scale_y_reverse(breaks=series$row,labels=series$label,expand=c(0,0)) +
  labs(title="Non-B6 dosage across adult assays and developmental controls",
    subtitle="Red lines mark Math1-Cre on chromosome 8 and Bap1 on chromosome 14. White indicates no call at 10 shared-site reads.",
    x="Chromosome   |   1 Mb windows",y=NULL) +
  theme_minimal(base_size=10) +
  theme(panel.grid=element_blank(),legend.position="bottom",axis.text.y=element_text(size=7,colour="#27303c"),
        plot.title=element_text(face="bold"),plot.subtitle=element_text(size=9))
ggsave(file.path(figures,"dosage_heatmap.pdf"),d,width=16,height=12,device=grDevices::cairo_pdf)
ggsave(file.path(figures,"dosage_heatmap.png"),d,width=16,height=12,dpi=200)
cat("Saved",nrow(cells),"display cells in",out,"and dosage images in",figures,"\n")
