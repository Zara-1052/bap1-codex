# 46_ring_dna/section_46ad_direct_review.R
# Can we recover the four activity groups without the regional DNA cache?
# Unit: a fresh peak join and one Tabix query per library and candidate summit.
# Inputs: original DiffBind, control H3K27ac and exclusion BEDs, 16 raw count exports.
# Outputs: 46_ring_dna/review/{candidates.tsv,direct_summits.tsv.gz,measurements.rds,
# effects.tsv,diagnostics.tsv}. Working directory: research/R
# Rscript 46_ring_dna/section_46ad_direct_review.R

suppressPackageStartupMessages({library(Rsamtools);library(dplyr)})
source("shared/age_effects.R")
source("shared/external_sites.R")
source("shared/precision.R")
out <- "46_ring_dna/review"
dir.create(out,showWarnings=FALSE)
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
mariner <- file.path(repos,"mariner_hi-c")
lab <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir")
ub_file <- file.path(mariner,"peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
ring_file <- Sys.glob(file.path(lab,"DPA/fin_forfigures/260929_adult_Ring1B_3rep/*diffbind_results_ap.txt"))
ac_file <- file.path(lab,"Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
pools <- dna_pools()
autosomes <- paste0("chr",1:19)
labels <- c("both_active","both_other","ub_active","ub_other")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
bed <- function(file) data.table::fread(file,header=FALSE,select=1:3,
               col.names=c("chrom","start","end"),data.table=FALSE)
mask <- bind_rows(bed(file.path(mariner,"tads/cre_artifact_blacklist.bed")),
                  bed(file.path(mariner,"abc/reference/mm10_merged_blacklist.bed")))
acetylation <- bed(ac_file)

# 1. Independently define the populations from the complete peak files,
# with neither a DNA coverage nor a DNA effect requirement at this point.
clean_peaks <- function(file) {
  stopifnot(length(file)==1L)
  x <- data.table::fread(file,data.table=FALSE) %>% filter(Peak_Chr %in% autosomes) %>%
    mutate(chrom=Peak_Chr,start=Peak_Start-1L,end=Peak_End,row=row_number()-1L)
  stopifnot(all(x$end-x$start==x$width))
  x[!overlaps_bed(x,mask), ]
}
ub <- clean_peaks(ub_file)
ring <- clean_peaks(ring_file)
peaks <- ub %>% filter(FDR<.05,Fold>0,Summit_Chr==chrom,Summit_End-Summit_Start==400)
stopifnot(all(is.finite(peaks$Summit_Start)),all(peaks$Summit_Start%%1==0))
# The first review failed on non-integer coordinate dtype. Coerce only
# after checking that no fractional coordinate would be truncated.
peaks$center <- as.integer(peaks$Summit_Start)+199L
key <- peaks[c("chrom","center")]
single_center <- !duplicated(key) & !duplicated(key,fromLast=TRUE)
clean <- !overlaps_bed(around_center(peaks,2000L),mask)
peaks <- peaks[single_center & clean & peaks$center>=peaks$start & peaks$center<peaks$end, ]
ring <- filter(ring,FDR>=.05 | Fold>0)
hits <- GenomicRanges::findOverlaps(as_bed_ranges(around_center(peaks,0L)),as_bed_ranges(ring))
query <- S4Vectors::queryHits(hits)
stopifnot(!anyDuplicated(query))
q <- peaks[query,c("row","chrom","center")]
new <- ring$FDR[S4Vectors::subjectHits(hits)]<.05
point <- around_center(q,0L)
active <- overlaps_bed(point,acetylation)
for (shift in c(-1L,1L)) {
  shifted <- transform(acetylation,start=start+shift,end=end+shift)
  cat("Shift",shift,"changed labels",sum(active!=overlaps_bed(point,shifted)),"\n")
}
q$group <- labels[1L+2L*(!new)+(!active)]
q <- arrange(q,chrom,center,.locale="C")
print(count(q,group))
data.table::fwrite(q,file.path(out,"candidates.tsv"),sep="\t")

# 2. Read a padded interval for each summit, then match the original
# one-based C coordinates and keep only positive-depth core and flank
# records shared by all 16 libraries. Identify repeated observations by
# the combination of candidate index and position.
files <- file.path(repos,ifelse(pools$stage=="P12","bigwig/quant_CG","quant_CG_adult"),
                   paste0(pools$sample_id,".genome.modc_quant.tsv.gz"))
intervals <- GenomicRanges::GRanges(sub("chr","",q$chrom),
          IRanges::IRanges(q$center-2003L,q$center+2005L))
read_peaks <- function(i) {
  stream <- Rsamtools::TabixFile(files[i])
  open(stream)
  on.exit(close(stream))
  header <- Rsamtools::headerTabix(stream)$header
  stopifnot(header[1]=="# Chrom Start num_modC num_mC num_hmC num_C num_total strand")
  lines <- Rsamtools::scanTabix(stream,param=intervals)
  z <- data.table::fread(text=paste(unlist(lines,use.names=FALSE),collapse="\n"),header=FALSE,sep="\t",
      col.names=c("chr","start","modified","mc","hmc","unmodified","total","strand"),data.table=FALSE)
  block <- rep(seq_len(nrow(q)),lengths(lines))
  position <- z$start-1L
  distance <- abs(position-q$center[block])
  n <- z$modified+z$unmodified
  stopifnot(all(z$strand=="."),all(z$chr==as.integer(sub("chr","",q$chrom[block]))),
            all(z$mc+z$hmc<=z$modified),all(z$modified<=n & n<=z$total))
  use <- n>0 & (distance<=200 | (distance>500 & distance<=2000))
  # Encode the candidate and the position exactly as a double integer.
  index <- block[use]*2^28+position[use]
  stopifnot(!anyDuplicated(index))
  cat(pools$sample_id[i],length(index),"peak and position pairs\n")
  list(index=index,m=z$modified[use],n=n[use])
}
reads <- parallel::mclapply(1:16,read_peaks,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(reads,is.list,TRUE))
if (length(bad)) stop(pools$sample_id[bad[1]]," ",reads[[bad[1]]])
shared <- sort(Reduce(base::intersect,lapply(reads,"[[","index")))
id <- shared%/%2^28
position <- shared%%2^28
core <- abs(position-q$center[id])<=200
ids <- lapply(reads,function(x) match(shared,x$index))
m <- do.call(cbind,Map(function(x,i) x$m[i],reads,ids))
depth <- do.call(cbind,Map(function(x,i) x$n[i],reads,ids))
colnames(m) <- colnames(depth) <- pools$sample_id
q$used <- tabulate(id[core],nbins=nrow(q))
q$flank <- tabulate(id[!core],nbins=nrow(q))
eligible <- q$used>0 & q$flank>0
print(table(q$group,eligible))
data.table::fwrite(q[!eligible, ],file.path(out,"missing_coverage.tsv"),sep="\t")
collapse <- function(y,selected) {
  sums <- rowsum(y[selected,,drop=FALSE],id[selected])
  sums[match(which(eligible),as.numeric(rownames(sums))),,drop=FALSE]
}
observed <- q[eligible,c("row","group","chrom","center","used","flank")]
values <- list(equal_CGs=collapse(100*m/depth,core)/observed$used,
               pooled_counts=100*collapse(m,core)/collapse(depth,core),
               flanks=collapse(100*m/depth,!core)/observed$flank)
saveRDS(list(sites=observed,values=values),file.path(out,"measurements.rds"))
write_precise(data.frame(observed,values$equal_CGs,check.names=FALSE),file.path(out,"direct_summits.tsv.gz"))

# 3. Contrast equal summits with weighting by the number of common CGs.
# One library supplies one observation to the age-specific regression.
# Reuse the four adult pairs for all sixteen possible sign assignments.
margins <- rbind(batch=c(-1,1,-1,1),sex=c(-1,-1,1,1),cross=c(1,-1,-1,1))/2
signs <- as.matrix(expand.grid(rep(list(c(-1,1)),4)))[,4:1]/4
rownames(signs) <- paste0("assignment",0:15)
results <- diagnostics <- list()
for (method in names(values)) for (scheme in c("equal_summits","eligible_CGs")) {
  w <- if (scheme=="equal_summits") rep(1,nrow(observed)) else
       if (method=="flanks") observed$flank else observed$used
  means <- setNames(lapply(labels,function(g) {
    use <- observed$group==g
    colSums(values[[method]][use, ]*w[use])/sum(w[use])
  }),labels)
  means$ac_gap_both <- means$both_active-means$both_other
  means$ac_gap_ub <- means$ub_active-means$ub_other
  means$difference <- means$ac_gap_both-means$ac_gap_ub
  for (group in names(means)) {
    y <- means[[group]]
    label <- data.frame(summarize=method,weight=scheme,group)
    row <- data.frame(label,as.list(y),check.names=FALSE)
    for (age in c("P12","adult")) {
      i <- pools$stage==age
      d <- pools[i, ]
      d$score <- y[i]
      model <- if (age=="P12") lm(score~condition+sex,data=d) else
                                  lm(score~condition+sex+factor(batch),data=d)
      row[[age]] <- coef(model)["conditionmutant"]
      bounds <- confint(model,"conditionmutant")
      row[[paste0(age,"_lo")]] <- bounds[1]
      row[[paste0(age,"_hi")]] <- bounds[2]
    }
    results[[length(results)+1L]] <- row
    a <- y[9:12]
    b <- y[13:16]
    diagnostics[[length(diagnostics)+1L]] <- bind_rows(
     data.frame(label,contrast=rownames(margins),control=as.vector(margins%*%a),mutant=as.vector(margins%*%b)),
     data.frame(label,contrast=rownames(signs),delta=as.vector(signs%*%(b-a))))
  }
}
effects <- bind_rows(results)
print(filter(effects,group=="difference") %>% select(summarize,weight,P12,adult,adult_lo,adult_hi))
write_precise(effects,file.path(out,"effects.tsv"))
write_precise(bind_rows(diagnostics),file.path(out,"diagnostics.tsv"))
cat(nrow(observed),"direct measurements saved in",out,"\n")
