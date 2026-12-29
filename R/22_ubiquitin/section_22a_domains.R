# 22_ubiquitin/section_22a_domains.R
# Where in the adult control cerebellum are active and Polycomb domains?
# Unit: one 50 bp mm10 autosomal bin, later grouped into contiguous segments.
# Inputs: control consensus peaks, full-width DiffBind peaks, laboratory and
# full reference FASTAs, assembly gaps and vM25 gene spans.
# Outputs: tables/labels/chr*.rds, tables/segments.rds and territory tables.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22a_domains.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
annotation <- "/data2/rs_256/workdir/Func_annotation_v2"
epi <- file.path(annotation,"subtracted_bedfiles/consensus/Epi")
adult <- file.path(repos,"early-modality/data/PI/adult")
genes_bed <- file.path(repos,"mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
masked_fasta <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
full_fasta <- file.path(work,"reference_data/mm10.fa")
out <- "22_ubiquitin/tables"
label_dir <- file.path(out,"labels")
dir.create(label_dir,recursive=TRUE,showWarnings=FALSE)

# 22a.1  Choose control peaks independently of the genotype comparison ----
# Lab BED starts and ends enter unchanged. The same is true of the GENCODE
# vendor spans in this historical calculation. Keep DiffBind outcomes as
# a second annotation rather than using them to define the control classes.
consensus <- c(ac="K27ac",k4="K4me3",atac="ATAC",me3="K27me3",ub="K119ub")
peaks <- lapply(consensus,function(mark)read_bed(file.path(epi,paste0(mark,"_ctrl.bed"))))
overlays <- setNames(lapply(overlay_names[-1],function(k)
  read_bed(file.path(adult,paste0("K119ub_fullpeak_",k,".bed")))),overlay_names[-1])
genes <- read_gene_spans(genes_bed)
gaps <- read_bed(file.path(annotation,"mm10_gaps.bed"))
sizes <- fread(paste0(masked_fasta,".fai"),header=FALSE)
full_sizes <- fread(paste0(full_fasta,".fai"),header=FALSE)
lengths <- sizes$V2[match(mouse_autosomes,sizes$V1)]
stopifnot(all(lengths == full_sizes$V2[match(mouse_autosomes,full_sizes$V1)]))
print(vapply(peaks,nrow,integer(1)))
print(vapply(overlays,nrow,integer(1)))
cat(nrow(genes),"gene spans and",nrow(gaps),"assembly gaps\n")

# 22a.2  Follow a bin through the priority rules ----
# An activity call is any control H3K27ac, H3K4me3 or ATAC overlap.
# A control H3K27me3 domain is class 6 only away from activity. Any
# shared bin is class 5. A control H2AK119ub peak that has neither
# kind of overlap gets class 3. The unreadable flag takes priority.
labels <- data.table(code=0:7,class=class_names)
print(labels)
fwrite(labels,file.path(out,"class_key.tsv"),sep="\t")
segments <- territories <- list()
segment_offset <- element_offset <- 0L
for (i in seq_along(mouse_autosomes)) {
  chr <- mouse_autosomes[i]
  n <- ceiling(lengths[i]/bin_bp)
  cat(format(Sys.time()), chr, n, "bins\n")
  hits <- lapply(peaks,function(bed)overlap_bins(bed[chrom==chr],n))
  genic <- overlap_bins(genes[chrom==chr],n)
  gap <- overlap_bins(gaps[chrom==chr],n)
  mask_fraction <- bin_readability(masked_fasta,chr,lengths[i])
  reference_fraction <- bin_readability(full_fasta,chr,lengths[i])
  lab <- control_classes(hits,genic,gap,mask_fraction,flank_bp=5000L)

  # If two records touch the same bin, a gain takes precedence over a
  # loss and both take precedence over an invariant peak.
  overlay <- integer(n)
  for (code in 3:1) {
    key <- overlay_names[code+1L]
    overlay[overlap_bins(overlays[[key]][chrom==chr],n)] <- code
  }
  if (i == 1L) {
    j <- which(hits$me3 & hits$ac)[1L]
    print(data.table(chrom=chr, start=(j-1L)*bin_bp, end=j*bin_bp, me3=hits$me3[j],ac=hits$ac[j],
                     fraction=mask_fraction[j], class=class_names[lab[j]+1L],overlay=overlay_names[overlay[j]+1L]))
  }
  # Reassign flanks and the mask separately. Keep the 50-base denominator
  # for bin-based territory even in the final partial bin.
  short <- control_classes(hits,genic,gap,mask_fraction,flank_bp=2000L)
  long <- control_classes(hits,genic,gap,mask_fraction,flank_bp=20000L)
  full <- control_classes(hits,genic,gap,reference_fraction,flank_bp=5000L)

  # The later H3K27me3 audit used maximal runs with constant control
  # class, DiffBind flag and control acetylation membership. Number bins
  # and segments from zero in the exported key.
  region <- readable_segments(chr,lab,overlay,hits,segment_offset,element_offset)
  segment_offset <- segment_offset + nrow(region$segments)
  element_offset <- element_offset + region$n_elements
  segments[[chr]] <- region$segments
  saved <- list(lab=lab,ovl=overlay,rf=float32(mask_fraction),lab2k=short,lab20k=long,
                full=full,full_rf=float32(reference_fraction),segment=region$bin_segment)
  saveRDS(saved,file.path(label_dir,paste0(chr,".rds")))
  cell <- lab*4L + overlay
  territories[[chr]] <- data.table(chrom=chr,cls=rep(class_names,each=4L),
                                   ovl=rep(overlay_names,8L),bins=tabulate(cell + 1L,nbins=32L))
  gc(verbose=FALSE)
}

# 22a.3  Which bins can be counted in a library share? ----
# The usable denominator omits class 7. Keep all 32 cells including
# unreadable overlaps so their contribution to historical ratios is visible.
territory <- rbindlist(territories)
coverage <- territory[, .(bins=sum(bins),bp=sum(as.numeric(bins)*bin_bp)),by=.(cls,ovl)]
wide <- dcast(coverage,cls~ovl,value.var="bins")
print(wide)
all_segments <- rbindlist(segments)
stopifnot(!anyDuplicated(all_segments$seg), sum(all_segments$n_bins)==coverage[cls!="unreadable",sum(bins)])
saveRDS(all_segments,file.path(out,"segments.rds"))
fwrite(territory,file.path(out,"territory_by_chrom.tsv"),sep="\t")
fwrite(coverage,file.path(out,"territory.tsv"),sep="\t")
fwrite(wide,file.path(out,"crosstab_territory_bins.tsv"),sep="\t")
cat(nrow(all_segments),"segments,",element_offset,"control active elements. Saved",out,"\n")
