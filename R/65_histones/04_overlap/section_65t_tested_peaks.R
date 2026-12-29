# 65_histones/04_overlap/section_65t_tested_peaks.R
# Which tested sites could show overlapping changes in accessibility,
# histone occupancy or the normal age difference in H2AK119ub?
# Unit    One tested DiffBind peak in mm10, identified by original row.
# Inputs  Six laboratory exports with appended summits, the study
#         exclusion mask and the control H3K27ac and H3K27me3 BEDs.
# Outputs 65_histones/04_overlap/tables/{reports,geometry,control_marks}.rds,
#         sources.tsv, exclusions.tsv.gz and input_summary.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65t_tested_peaks.R

source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "65_histones/04_overlap/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
work <- "/data2/rs_256/workdir"
dpa <- file.path(work,"DPA")
adult <- "/data2/codex/repos/mariner_hi-c/peaks/diffbind"
control <- file.path(work,"Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
inputs <- c(
  Dev=file.path(dpa,"Milo/261012_Milo_K119ub_ctrl_dev_diffbind/261012_Milo_K119ub_ctrl_dev_diffbind_diffbind_results_ap.txt"),
  GenoEarly=file.path(dpa,"early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results_ap.txt"),
  GenoLate=file.path(adult,"K119ub_diffbind_results_summit_appended_ap.txt"),
  K27ac=file.path(adult,"K27ac_diffbind_results_summit_appended_ap.txt"),
  K27me3=file.path(adult,"K27me3_diffbind_results_summit_appended_ap.txt"),
  ATAC=file.path(adult,"ATAC_allATAC_diffbind_results_summit_appended_ap.txt"))
references <- c(mask=file.path(work,"Func_annotation_v2/mm10_permutation_mask.bed"),
                ac=file.path(control,"K27ac_ctrl.bed"),me3=file.path(control,"K27me3_ctrl.bed"))
paths <- c(inputs,references)
sources <- data.frame(name=names(paths),path=paths,bytes=file.size(paths),
          sha256=vapply(paths,digest::digest,character(1),file=TRUE,algo="sha256"))
write_precise(sources,file.path(out,"sources.tsv"))
marks <- lapply(references,read_autosomes)
saveRDS(marks,file.path(out,"control_marks.rds"))

# 1. Distinguish the developmental control contrast from each genotype
# contrast. No absolute Fold threshold is added to the FDR rule.
tested <- function(assay) {
  d <- fread(inputs[[assay]],sep="\t",header=TRUE,na.strings=c("NA",""),data.table=FALSE)
  d$row <- seq_len(nrow(d))
  d$chrom <- d$Peak_Chr
  d$start <- d$Peak_Start
  d$end <- d$Peak_End
  d$autosome <- d$chrom %in% autosomes
  d$label <- ifelse(d$FDR<.05 & d$Fold>0,"up",ifelse(d$FDR<.05 & d$Fold<0,"dn","other"))
  d$dc <- if (assay=="Dev") d$Conc_late-d$Conc_early else d$Conc_mut-d$Conc_ctrl
  d$valid <- with(d,!is.na(Summit_Chr) & !is.na(Summit_Start) & !is.na(Summit_End) &
           Summit_Chr==chrom & Summit_Start<=end & Summit_End>=start & Summit_End-Summit_Start==400)
  bad <- with(d,autosome & (!complete.cases(start,end,Fold,FDR,dc) | end-start+1!=width |
             duplicated(d[bed_key]) | (FDR<.05 & Fold*dc<=0)))
  if (any(bad)) {print(head(d[bad,])); stop("Unexpected tested row in ",assay)}
  d
}
dev <- tested("Dev")
print(with(dev,table(autosome,label)))
print(head(subset(dev,autosome & !valid),2L))
reports <- setNames(lapply(names(inputs),tested),names(inputs))
summary <- do.call(rbind,lapply(names(reports),function(assay) {
  d <- subset(reports[[assay]],autosome)
  data.frame(assay,autosomal=nrow(d),valid=sum(d$valid),missing_summit=sum(is.na(d$Summit_Chr)),
      up=sum(d$label=="up"),dn=sum(d$label=="dn"),other=sum(d$label=="other"),
      fold_rho=cor(d$dc,d$Fold,method="spearman"))
}))
print(summary)
saveRDS(reports,file.path(out,"reports.rds"))
write_precise(summary,file.path(out,"input_summary.tsv"))

# 2. Restore inclusive DiffBind starts for the primary analyses.
# The historical comparison held the unshifted start fixed. A valid
# summit must intersect the parent. A broad peak uses the summit to
# locate its 10 kb cap only if the whole 401 bp summit fits inside.
shape <- function(report,mode) {
  x <- report[report$autosome,]
  shift <- as.integer(!startsWith(mode,"legacy"))
  d <- x[c("chrom","start","end","row","label","Fold","FDR")]
  d$start <- x$start-shift
  d$anchor <- "full"
  d$eligible <- TRUE
  if (mode %in% c("cap","legacy_cap")) {
    contained <- with(x,valid & Summit_Start>=start & Summit_End<=end)
    center <- ifelse(contained,(x$Summit_Start+x$Summit_End)%/%2L-shift,
                     (d$start+d$end)%/%2L)
    broad <- d$end-d$start>10000L
    d$anchor[broad] <- ifelse(contained[broad],"summit","peak_midpoint")
    d$start[broad] <- center[broad]-5000L
    d$end[broad] <- center[broad]+5000L
  } else if (mode=="summit") {
    d$eligible <- x$valid
    d$anchor <- "summit_window"
    d$start <- x$Summit_Start-1L
    d$end <- x$Summit_End
  }
  # Exclude a whole interval if any selected base touches the mask.
  # The summit sensitivity applies the mask to the summit itself.
  d$masked <- NA
  d$masked[d$eligible] <- hits(d[d$eligible,],marks$mask)
  use <- d$eligible & !d$masked
  stopifnot(!anyNA(use),all(d$end[use]>d$start[use]))
  d$exclusion <- ifelse(!d$eligible,"invalid_summit",ifelse(d$masked,"mask","retained"))
  d
}
example <- shape(dev,"full")
print(with(example,table(exclusion,label)))
print(head(subset(example,masked & label=="dn")))

# 3. Save each definition as a separate set of query rows. A summit
# can belong to more than one parent. These are retained here and
# excluded separately for the direct adult fragment study in 65y.
modes <- c("full","cap","summit","legacy_full","legacy_cap")
geometry <- list()
excluded <- list()
for (mode in modes) {
  coordinates <- lapply(reports,shape,mode=mode)
  geometry[[mode]] <- lapply(coordinates,function(x) x[x$exclusion=="retained",])
  for (name in names(coordinates)) {
    d <- coordinates[[name]]
    removed <- d[d$exclusion!="retained",]
    excluded[[paste(mode,name)]] <- data.frame(assay=name,mode,removed)
  }
}
saveRDS(geometry,file.path(out,"geometry.rds"))
write_precise(do.call(rbind,excluded),file.path(out,"exclusions.tsv.gz"))
print(sapply(geometry,function(collection) vapply(collection,nrow,integer(1))))
cat("Saved all report rows, tested populations and exclusions in",out,"\n")
