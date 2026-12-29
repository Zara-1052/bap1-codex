# 24_normalization/section_24na_samples_and_masks.R
# Which genomic regions might serve as a stable normalization reference?
# Units are a 50 bp bin, a candidate peak and a library in adult
# cerebellum or a Bap1 knockout ESC calibration experiment.
# Inputs are 20a, 22a, 24q, 25 Hox, 27e/f/i/o and the full peak BEDs.
# Outputs are tables/libraries.tsv, peaks.rds, masks/ and mask_counts.tsv.
# Working directory is research/R
# Rscript 24_normalization/section_24na_samples_and_masks.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/territories.R")
out <- peak_result_dir("24_normalization","tables")
mask_dir <- file.path(out,"masks")
dir.create(mask_dir,showWarnings=FALSE,recursive=TRUE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
manual <- file.path(repos,"mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed")
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character")
reference <- fread("27_esc/tables/calibration/conway_ev_scales.tsv")
conway <- readRDS("27_esc/tables/regions/autosomal_peaks.rds")
hox <- fread("25_assays/tables/hox_clusters.tsv")
readable <- fread("24_offsets/tables/mask_counts.tsv")[chrom %in% mouse_autosomes]
template <- c(ub="H2AK119ub",tri="H3K27me3",di="H3K36me2",input="input")

# 24na.1  Register comparable pairs without conflating their sampling schemes ----
# Adult comparisons use public collection dates. ESC units use submission
# pairs, with mouse and fly retained separately in the original calibration.
adult <- rbindlist(lapply(marks,function(assay) {
  d <- public[startsWith(public_name,paste0(assay,"Late"))]
  folder <- if (assay=="H3K27me3") "opus/fragments_me3_adult" else "fragments"
  d[,.(system="adult",mark=assay,name=public_name,run=run_accession,
        path=file.path(work,"retained",folder,paste0(run_accession,".parquet")),
        unit=collection_date,genotype=ifelse(grepl("Mut",public_name),"mut","ctrl"),sex,age)]
}))
esc <- reference[mark %in% names(template),.(system="esc",mark=template[mark],name=title,run=run_accession,
           path=file.path("27_esc/tables/species/full",paste0(gsm,".rds")),unit=paste0("pair",rep),
           genotype=ifelse(cell=="vec_ko","mut","ctrl"),sex=NA_character_,age=NA_character_,
           fly_only,mouse_only,autosomes,input_gsm,gsm)]
libraries <- rbind(adult,esc,fill=TRUE)
stopifnot(nrow(adult)==30L,nrow(esc)==14L,!anyDuplicated(libraries$name),all(file.exists(libraries$path)))
print(libraries[, .N,by=.(system,mark,genotype)])
write_precise(libraries,file.path(out,"libraries.tsv"))
write_precise(hox[,.(cluster=paste0("Hox",toupper(cluster)),ch=match(chrom,mouse_autosomes),
                    start=start10,end=end10,n_genes)],file.path(out,"hox.tsv"))
panels <- peak_panels(repos,conway)
print(vapply(panels,nrow,integer(1L)))
saveRDS(panels,file.path(out,"peaks.rds"))

# 24na.2  Reconstruct the original mask on concatenated chromosomes ----
# The old fragment p99 code used half-open BED ends but concatenated
# chromosomes before masking. A beyond-chromosome interval can then
# affect the next chromosome. Also save chromosome-clipped alternatives
# for half-open ends and the lab's inclusive-end convention.
m <- fread(manual,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
m <- m[chrom %in% mouse_autosomes]
readable[,offset:=cumsum(bins)-bins]
m[,first:=readable$offset[match(chrom,readable$chrom)]+start%/%50L+1L]
m[,last:=readable$offset[match(chrom,readable$chrom)]+(end-1L)%/%50L+1L]
spill <- m[end>readable$length[match(chrom,readable$chrom)]]
print(spill)
legacy <- logical(sum(readable$bins))
for (j in seq_len(nrow(m))) legacy[m$first[j]:m$last[j]] <- TRUE

# 24na.3  Define quiet bins before examining the genotype effects ----
# The original analysis dilates a peak class after unreadable bins
# are removed. An independent check instead dilates the BED peak union.
# Both use a 100 kb radius around control peaks. One variant also
# excludes 10 kb around any tested adult H2AK119ub peak.
control <- rbindlist(lapply(c("K27me3","K27ac","K4me3","ATAC","K119ub"),function(k)
  read_bed(file.path(epi,paste0(k,"_ctrl.bed")))))
reports <- list()
for (chr in mouse_autosomes) {
  bins <- readRDS(file.path("24_offsets/tables/mask",paste0(chr,".rds")))
  first <- readable[chrom==chr,offset]
  for (system in c("adult","esc")) {
    x <- if (system=="adult") adult_limits(chr) else esc_limits(chr)
    n <- length(x$class)
    stopifnot(n==bins$n)
    core <- x$class %in% 3:6
    overlay <- x$overlay!=0L
    direct <- if (system=="adult") overlap_bins(control[chrom==chr],n) else core
    quiet <- x$readable & x$class %in% 0:1
    far <- quiet & !nearby(core,100000L)
    far_nodb <- far & !nearby(overlay,10000L)
    far_check <- quiet & !nearby(direct,100000L)
    # Resolve every final partial window within one chromosome.
    free <- colSums(windows(core | overlay,200L))==0L
    rf <- float32(colMeans(windows(x$readable,20L)))
    repeated <- rep(free,each=10L)[seq_along(rf)]
    free10 <- colSums(windows(repeated,10L))==10L
    mean10 <- mean_ten(rf)
    direct10 <- float32(colMeans(windows(x$readable,200L)))
    direct100 <- float32(colMeans(windows(x$readable,2000L)))
    base <- data.table(chrom=chr,start=(seq_along(rf)-1L)*1000L,rf=rf,peakfree10k=repeated)
    broad <- data.table(chrom=chr,start=(seq_along(mean10)-1L)*10000L,rf=mean10,
                        peakfree=free10,rf_direct=direct10,peakfree_direct=free)
    hundred <- data.table(chrom=chr,start=(seq_along(direct100)-1L)*100000L,rf=direct100)
    masks <- if (system=="adult") list(historical=legacy[first+seq_len(n)],
                  clipped=bins$half_open,lab_end=bins$inclusive) else list(historical=logical(n))
    result <- list(class=as.raw(x$class),overlay=as.raw(x$overlay),readable=x$readable,
              far=far,far_nodb=far_nodb,far_check=far_check,bins1=base,bins10=broad,bins100=hundred,masks=masks)
    tag <- paste(system,chr,sep="_")
    reports[[tag]] <- data.table(system=system,chrom=chr,readable=sum(x$readable),far=sum(far),
                     far_nodb=sum(far_nodb),far_check=sum(far_check),free=sum(free),total=length(free),
                     cutoff_changes=sum((mean10>=.5)!=(direct10>=.5)),
                     clipping=if (system=="adult") sum(masks$historical!=masks$clipped) else 0L)
    saveRDS(result,file.path(mask_dir,paste0(tag,".rds")))
    cat(tag,"readable",sum(x$readable),"more than 100 kb from control peaks",sum(far),"\n")
  }
}
summary <- rbindlist(reports)
print(summary[,lapply(.SD,sum),by=system,.SDcols=setdiff(names(summary),c("system","chrom"))])
write_precise(summary,file.path(out,"mask_counts.tsv"))
cat("Saved normalization masks and candidate peaks in",out,"\n")

