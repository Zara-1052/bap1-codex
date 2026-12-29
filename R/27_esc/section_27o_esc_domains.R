# 27_esc/section_27o_esc_domains.R
# Where are active, Polycomb and quiet regions in an independent ESC
# reference? How much area changes when the control IP defines its own peaks?
# Unit: one autosomal 50 bp bin, with actual width for the final bin.
# Inputs: 22a sequence readability, 27f ESC peaks, vendor genes, gaps
# and the ENCODE mm10 blacklist. No genotype effect defines a class.
# Outputs: tables/composition/ per-bin labels, assembly masks, class
# totals and territory for three separate choices of WT peak library.
# Working directory: research/R
# Rscript 27_esc/section_27o_esc_domains.R

library(data.table)
setDTthreads(1L)
source("22_ubiquitin/bin_annotations.R")
root <- "27_esc/tables"
out <- file.path(root,"composition")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
genes <- read_gene_spans(file.path(repos,"mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"))
gaps <- read_bed(file.path(lab,"workdir/Func_annotation_v2/mm10_gaps.bed"))
blacklist <- read_bed(file.path(lab,"workdir/milo/joint_state/h2az-joint-states-pipeline/resources/mm10-blacklist.v2.bed.gz"))
lengths <- fread("04_reference/tables/sequence.tsv")
peaks <- readRDS(file.path(root,"regions/autosomal_peaks.rds"))
available <- fread(file.path(root,"regions/conway_peaks.tsv"))
masks <- c("esc","lab","gaps")
spec <- data.table(source=c("nonvector","ev1","ev2"),
          me3=c("GSM4958808","GSM4958831","GSM5315895"),
          ub=c("GSM4958805","GSM4958827","GSM5315894"),ac="GSM4958814")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
print(available[gsm %in% unlist(spec[,.(me3,ub,ac)]),.(gsm,title,auto)])
fwrite(spec,file.path(out,"peak_sets.tsv"),sep="\t")

# 27o.1  Assign classes at the resolution of the cerebellar measurements ----
# Only H3K27ac is available as an activity indicator here. Near a peak
# means within the stated number of complete 50 bp bins. Keep the same
# primary class while recording distance to Polycomb or to any peak.
nearby <- function(positive,radius) {
  k <- as.integer(radius/50L)
  sums <- c(0L,cumsum(positive))
  j <- seq_along(positive)
  sums[pmin(length(j),j+k)+1L]>sums[pmax(j-k,1L)]
}
report <- territory <- list()
for (i in seq_len(nrow(spec))) {
  variant <- spec[i]
  dir.create(file.path(out,variant$source),showWarnings=FALSE)
  dir.create(file.path(out,variant$source,"labels"),showWarnings=FALSE)
}
for (chr in mouse_autosomes) {
  length_bp <- lengths[chrom==chr,length]
  n <- ceiling(length_bp/50L)
  rf <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))
  # As in 22a, sequence fractions use a denominator of 50 even at the
  # last partial bin. The territory below uses its actual width.
  gap <- overlap_bins(gaps[chrom==chr],n)
  black <- overlap_bins(blacklist[chrom==chr],n)
  genic <- overlap_bins(genes[chrom==chr],n)
  mask <- list(esc=rf$full_rf<.5 | gap | black,lab=rf$rf<.5 | gap,gaps=rf$full_rf<.5 | gap)
  stopifnot(all(mask$lab==(rf$lab==7L)))
  bits <- as.raw(mask$esc+2L*mask$lab+4L*mask$gaps)
  acetylation <- overlap_bins(peaks[[spec$ac[1L]]][chrom==chr],n)
  for (i in seq_len(nrow(spec))) {
    variant <- spec[i]
    source_id <- variant$source
    me3 <- overlap_bins(peaks[[variant$me3]][chrom==chr],n)
    ub <- overlap_bins(peaks[[variant$ub]][chrom==chr],n)
    core <- acetylation | me3 | ub
    class <- integer(n)
    class[genic] <- 1L
    class[nearby(core,5000L)] <- 2L
    class[ub] <- 3L
    class[acetylation & !me3] <- 4L
    class[acetylation & me3] <- 5L
    class[me3 & !acetylation] <- 6L
    near_pc <- nearby(me3 | ub,5000L)
    deep <- !nearby(core,25000L)
    overlay <- as.integer(near_pc)+2L*deep
    key <- paste(source_id,chr)
    saveRDS(list(class=as.raw(class),overlay=as.raw(overlay),mask=bits),
           file.path(out,source_id,"labels",paste0(chr,".rds")))
    report[[key]] <- cbind(source_id,chrom=chr,bins=n,
       as.data.table(as.list(setNames(tabulate(class+1L,nbins=7L),class_names[1:7]))),
       data.table(mask_esc=sum(mask$esc),mask_lab=sum(mask$lab),mask_gaps=sum(mask$gaps),
                  blacklist=sum(black),near_pc=sum(near_pc),deep=sum(deep)))
    for (rule in masks) {
      label <- class
      label[mask[[rule]]] <- 7L
      code <- label*4L+overlay
      bp <- tabulate(code+1L,nbins=32L)*50L
      bp[code[n]+1L] <- bp[code[n]+1L]-(n*50-length_bp)
      stopifnot(sum(bp)==length_bp)
      territory[[paste(key,rule)]] <- data.table(source_id,mask=rule,chrom=chr,
                  class_code=rep(0:7,each=4L),overlay=rep(0:3,8L),bp,
                  class=rep(class_names,each=4L))
    }
  }
  cat(format(Sys.time()),chr,n,"bins in each of",nrow(spec),"peak sets\n")
  gc(verbose=FALSE)
}

# 27o.2  Compare eligible area under each mask ----
# Keep empty categories in the RDS so a zero count is distinct from a
# missing category. The sparse table contains only positive area.
labels <- rbindlist(report)
area <- rbindlist(territory)
print(area[mask=="esc" & class=="me3_only",.(domain_Mb=sum(bp)/1e6),by=source_id])
for (key in spec$source) {
  folder <- file.path(out,key)
  fwrite(labels[source_id==key,!"source_id"],file.path(folder,"label_bins_by_chrom.tsv"),sep="\t")
  fwrite(area[source_id==key & bp>0,!"source_id"],file.path(folder,"territory_by_chrom.tsv.gz"),sep="\t")
}
saveRDS(area,file.path(out,"territory.rds"))
cat("Saved WT ESC annotations in",out,"\n")
