# 27_esc/section_27p_esc_midpoints.R
# How many fragments of each library support each control-defined class?
# Unit: an autosomal ESC midpoint in one of 16 archive blocks.
# Inputs: 27e endpoints, 27f WT peak coordinates and 27o class masks.
# Outputs: tables/composition/ counts by block, chromosome and endpoint
# rule, plus exact-base membership without the 50 bp masks.
# Working directory: research/R
# Rscript 27_esc/section_27p_esc_midpoints.R

library(data.table)
setDTthreads(1L)
source("22_ubiquitin/bin_annotations.R")
root <- "27_esc/tables"
out <- file.path(root,"composition")
sets <- fread(file.path(out,"peak_sets.tsv"))
samples <- fread(file.path(root,"calibration/conway_ev_scales.tsv"))
peaks <- readRDS(file.path(root,"regions/autosomal_peaks.rds"))
autosomes <- mouse_autosomes
masks <- c("esc","lab","gaps")
modes <- c("all","unique")
n_blocks <- 16L
group_key <- CJ(class_code=0:7,overlay=0:3)
group_key[,class:=class_names[class_code+1L]]

# 27p.1  Define an independent base-level lookup ----
# For a true base-level test, take the union before asking whether
# the central base falls inside. An alternate calculation widens the
# H3K27me3 peaks to the nearest bin edges before the same lookup.
union_bed <- function(d,pad=0L) {
  intervals <- IRanges::reduce(IRanges::IRanges(d$start+1L-pad,d$end+pad))
  list(start=IRanges::start(intervals)-1L,end=IRanges::end(intervals))
}
overlaps <- function(pos,region) {
  if(!length(region$start)) return(rep(FALSE,length(pos)))
  j <- findInterval(pos,region$start)
  j>0L & pos<region$end[pmax(1L,j)]
}
whole_chr <- list()
for (chr in autosomes) {
  peak_spans <- function(id) peaks[[id]][chrom==chr,.(start,end)]
  ac <- peak_spans(sets$ac[1L])
  me3 <- peak_spans(sets$me3[1L])
  ub <- peak_spans(sets$ub[1L])
  nearest <- union_bed(rbind(ac,me3,ub),5000L)
  whole_chr[[chr]] <- list(me3=union_bed(me3),ac=union_bed(ac),near=nearest)
}

# 27p.2  Assign the left central base, then the bin and the mask ----
# The duplicate flag is tied to a sorted endpoint pair in 27e.
# Ignore the flag for the main estimate. Keep the stratum of the first
# distinct endpoint in the sensitivity branch.
exact <- list()
for (i in seq_len(nrow(sets))) {
  spec <- sets[i]
  folder <- file.path(out,spec$source)
  annotations <- list()
  for (chr in autosomes) {
    annotation <- readRDS(file.path(folder,"labels",paste0(chr,".rds")))
    me3 <- peaks[[spec$me3]][chrom==chr,.(start=(start%/%50L)*50L,end=((end-1L)%/%50L+1L)*50L)]
    annotations[[chr]] <- c(annotation,list(widened=union_bed(me3)))
  }
  dims <- list(gsm=samples$gsm,mode=modes,mask=masks,chrom=autosomes,
               stratum=as.character(0:15),code=as.character(0:31))
  result <- array(0L,dim=lengths(dims),dimnames=dims)
  measured <- checks <- list()
  for (j in seq_len(nrow(samples))) {
    sample <- samples[j]
    fragments <- readRDS(file.path(root,"species/full",paste0(sample$gsm,".rds")))
    stopifnot(nrow(fragments)==sample$autosomes,sum(!fragments$duplicate)==sample$unique_endpoints)
    direct <- labeled <- quiet <- domains <- active <- 0L
    positions <- split(seq_len(nrow(fragments)),fragments$ch)
    for (k in seq_along(autosomes)) {
      chr <- autosomes[k]
      f <- fragments[positions[[as.character(k)]]]
      z <- annotations[[chr]]
      midpoint <- f$left+(f$span-1L)%/%2L
      index <- midpoint%/%50L+1L
      if (any(index>length(z$class))) stop("Invalid placement in ",sample$gsm," ",chr)
      label <- as.integer(z$class[index])
      bit <- as.integer(z$mask[index])
      overlay <- as.integer(z$overlay[index])
      direct <- direct+sum(overlaps(midpoint,z$widened))
      labeled <- labeled+sum(label %in% c(5L,6L))
      if (i==1L) {
        raw <- whole_chr[[chr]]
        m <- overlaps(midpoint,raw$me3)
        a <- overlaps(midpoint,raw$ac)
        domains <- domains+sum(m & !a)
        active <- active+sum(a & !m)
        quiet <- quiet+sum(!overlaps(midpoint,raw$near))
      }
      for (p in seq_along(masks)) {
        code <- label
        code[bitwAnd(bit,2L^(p-1L))!=0L] <- 7L
        cell <- code*4L+overlay
        joint <- f$stratum*32L+cell+1L
        for (method in seq_along(modes)) {
          use <- if(method==1L) joint else joint[!f$duplicate]
          counts <- matrix(tabulate(use,nbins=32L*n_blocks),nrow=n_blocks,byrow=TRUE)
          result[j,method,p,k,,] <- counts
          n <- colSums(counts)
          measured[[paste(j,k,p,method)]] <- cbind(gsm=sample$gsm,mode=modes[method],mask=masks[p],
                                      chrom=chr,group_key[n>0L],n=n[n>0L])
        }
      }
    }
    stopifnot(direct==labeled,sum(result[j,"all","esc",,,])==nrow(fragments),
              sum(result[j,"unique","esc",,,])==sample$unique_endpoints)
    checks[[j]] <- sample[,.(gsm,run=run_accession,title,autosomes,unique=unique_endpoints,
          me3_painted_direct=direct,me3_painted_labels=labeled,agree=direct==labeled)]
    if (i==1L) exact[[j]] <- sample[,.(mark,rep=paste0("rep",rep),
         genotype=fifelse(cell=="vec_wt","WT","KO"),run=run_accession,
         me3_only=domains,active,quiet,total=autosomes)]
    cat(spec$source,sample$gsm,"bin-level H3K27me3",direct,"of",nrow(fragments),"\n")
  }
  saveRDS(result,file.path(folder,"counts.rds"))
  fwrite(rbindlist(measured),file.path(folder,"fragment_counts_by_chrom.tsv.gz"),sep="\t")
  fwrite(rbindlist(checks),file.path(folder,"count_checks.tsv"),sep="\t")
}
fwrite(rbindlist(exact),file.path(out,"base_membership.tsv"),sep="\t")
cat("Saved all chromosome and archive-block counts in",out,"\n")
