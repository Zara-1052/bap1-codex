# 46_ring_dna/section_46i_summit_context.R
# What genomic neighborhoods surround the two supported summit panels?
# Unit: one 46a summit within its original assay.
# Inputs: 46a peaks, GENCODE coding starts, CpG islands, consensus BED files,
# normalized PC1 and the 04a packed visibility mask.
# Outputs: 46_ring_dna/tables/{context.rds,peak_sources.tsv}
# Working directory: research/R
# Rscript 46_ring_dna/section_46i_summit_context.R

source("shared/dyad_counts.R")
source("shared/external_sites.R")
tables <- "46_ring_dna/tables"
consensus <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
files <- c(ctrl_ac="Epi/K27ac_ctrl.bed",mut_ac="Epi/K27ac_mut.bed",ctrl_me3="Epi/K27me3_ctrl.bed",
           mut_me3="Epi/K27me3_mut.bed",young_ac="P12/P12_K27ac_ctrl.bed",young_me3="P12/P12_K27me3_ctrl.bed")
sites <- readRDS(file.path(tables,"peaks.rds"))
data.table::setDTthreads(2L)
read_region <- function(key) data.table::fread(file.path("03_regions/tables",paste0(key,".tsv.gz")),
                        data.table=FALSE,na.strings="NA")
genes <- read_region("genes")
islands <- read_region("islands")
ring <- read_region("ring")
gains <- subset(ring,clean & valid_summit & direction=="gain")
auto <- paste0("chr",1:19)
genome <- BSgenome.Mmusculus.UCSC.mm10::Mmusculus
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. A single summit base, a ±200 bp window and the entire peak can give
# different overlap calls. Here apply the historical single-base definition.
labels <- records <- list()
point <- around_center(sites,0L)
for (name in names(files)) {
  file <- file.path(consensus,files[[name]])
  peaks <- data.table::fread(file,select=1:3,header=FALSE,data.table=FALSE,col.names=c("chrom","start","end"))
  labels[[name]] <- overlaps_bed(point,peaks)
  records[[name]] <- data.frame(name,file,width=nrow(peaks),sha256=digest::digest(file=file,algo="sha256"))
}
data.table::fwrite(do.call(rbind,records),file.path(tables,"peak_sources.tsv"),sep="\t")
print(table(primary=labels$ctrl_ac,earlier=labels$young_ac))
print(table(center=labels$ctrl_ac,window=sites$peak_ctrl_ac))

# 2. Candidate starts include every autosomal coding gene. The nearest
# gene has no automatic regulatory interpretation. Choose the left position
# when both are equally close, resolving coincident starts by gene ID order.
closest <- function(center,position) {
  k <- findInterval(center,position,left.open=TRUE)
  left <- pmax(k,1L)
  right <- pmin(k+1L,length(position))
  ifelse(abs(center-position[left])<=abs(center-position[right]),left,right)
}
probe_chr <- function(chr) {
  i <- which(sites$chrom==chr)
  p <- sites$center[i]
  coding <- genes[genes$chrom==chr, ]
  coding <- coding[order(coding$tss,coding$gene_id,method="radix"), ]
  gene <- coding[closest(p,coding$tss),c("gene_id","name","ensembl","clean","strand","tss")]
  stopifnot(all(abs(gene$tss-p)==sites$tss_dist_coding[i]))
  names(gene) <- paste0("nearest_",names(gene))
  cgi <- islands[islands$chrom==chr, ]
  edges <- sort(c(cgi$start,cgi$end-1L))
  distance <- abs(p-edges[closest(p,edges)])
  inside <- findInterval(p,sort(cgi$start))>findInterval(p,sort(cgi$end))

  # Count CG starts in the same 1,001 bases as the GC measurement.
  # The final included cytosine can use the next base to finish its CG.
  sequence <- genome[[chr]]
  region <- Biostrings::Views(sequence,start=p-499L,width=1001L)
  gc <- rowSums(Biostrings::letterFrequency(region,c("G","C"))) / 1001
  extended <- Biostrings::Views(sequence,start=p-499L,width=1002L)
  cpg <- Biostrings::vcountPattern("CG",extended)
  context <- data.frame(i,distance_island=ifelse(inside,0,distance),island_edge=distance,gc,cpg,gene,row.names=NULL)
  visibility <- read_visibility(chr)
  for (w in c(75L,200L,500L,2000L))
    context[[paste0("visible_",w)]] <- visibility_counts(visibility,p-w,p+w+1L)/(2*w+1L)

  # Count other clean gain summits even if they lack complete DNA.
  neighbors <- sort(gains$center[gains$chrom==chr])
  for (w in c(2000L,10000L,25000L,50000L))
    context[[paste0("gains_",w)]] <- site_bounds(neighbors,p-w,p+w+1L)$n-site_bounds(neighbors,p,p+1L)$n
  cat(chr,length(i),"centers,",sum(inside),"in islands\n")
  context
}
parts <- parallel::mclapply(auto,probe_chr,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
context <- dplyr::bind_rows(parts)
context <- context[order(context$i), ]
stopifnot(identical(context$i,seq_len(nrow(sites))))
context <- data.frame(sites[c("panel","row","chrom","center")],labels,context[-1],row.names=NULL)

# 3. Require a clean 25 kb compartment bin for each PC1 assignment.
# The absence of a compartment score stays missing.
for (age in c("P13","adult")) {
  pc <- read_region(paste0(age,"_pc1"))
  k <- match(paste(sites$chrom,sites$center%/%25000L*25000L),paste(pc$chrom,pc$start))
  k[!is.na(k) & !pc$clean[k]] <- NA_integer_
  context[[paste0("pc_",age,"_c")]] <- pc$wt[k]
  context[[paste0("pc_",age,"_d")]] <- pc$delta[k]
}
print(head(context[c("panel","row","chrom","center","nearest_name","ctrl_ac","visible_500","gains_10000")]))
saveRDS(context,file.path(tables,"context.rds"))
cat("Saved summit annotations in",tables,"\n")
