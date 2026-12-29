# 24_scale/section_24k_peak_selection.R
# Does using control peaks to define quiet bins exaggerate a genotype shift?
# Unit: a peak-source library crossed with an outcome collection date.
# Inputs: all adult control and mutant H2AK119ub SEACR BEDs, consensus
# and full-width tests, 22a labels, 22d midpoints and the 24e1 registry.
# Outputs: tables/selection/ peak-source overlaps, quiet counts, pooled
# date comparisons and the out-of-sample model for selection bias.
# Working directory: research/R
# Rscript 24_scale/section_24k_peak_selection.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
subtracted <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles"
epi <- file.path(subtracted,"consensus/Epi")
pi_dir <- file.path(repos,"early-modality/data/PI/adult")
labels <- file.path(overlay_root,"labels")
midpoints <- "22_ubiquitin/tables/midpoints"
catalog <- fread("24_scale/tables/trace/version_hashes.tsv",colClasses=list(character="date"))
out <- file.path(peak_result_dir("24_scale","tables"),"selection")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
adult <- list.files(subtracted,pattern="^(230927|240103|240725|250514).*H2AK119ub.*subtracted.bed$")
controls <- adult[grepl("ctrl",adult)]
mutants <- adult[grepl("_mut|-mut-",adult)]
historical <- mutants[grepl("_mut",mutants)]
stopifnot(length(controls)==6L,length(mutants)==6L,length(historical)==4L)

# 24k.1  Which peak lists depend on these 12 outcome libraries? ----
# Here the original provenance check includes chrX. Compare full BED
# rows without padding. July mutant filenames use hyphens, which the
# first file pattern missed. Save both candidate lists and consequences.
all_peaks <- function(path) {
  d <- fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
  if (workbook_start && grepl("K119ub_fullpeak_",basename(path),fixed=TRUE)) d[,start:=start-1L]
  GenomicRanges::GRanges(d$chrom,IRanges::IRanges(d$start+1L,d$end))
}
individual <- setNames(lapply(file.path(subtracted,adult),all_peaks),adult)
names_epi <- c("K119ub_mut","K119ub_mut_v3","K119ub_consensus","K119ub_consensus_v3","K119ub_ctrl")
names_db <- c("up","down","invariant")
paths <- c(file.path(epi,paste0(names_epi,".bed")),
           file.path(pi_dir,paste0("K119ub_fullpeak_",names_db,".bed")))
targets <- setNames(lapply(paths,all_peaks),c(names_epi,paste("DiffBind",names_db)))
membership <- lapply(targets,function(d)
  vapply(individual,function(p) GenomicRanges::countOverlaps(d,p)>0L,logical(length(d))))
saveRDS(membership,file.path(out,"peak_library_hits.rds"))
overlaps <- rbindlist(lapply(names(targets),function(k) {
  m <- membership[[k]]
  ctrl <- rowSums(m[,controls])>0L
  mut <- rowSums(m[,mutants])>0L
  old <- rowSums(m[,historical])>0L
  data.table(set=k,n=nrow(m),control=sum(ctrl),mutant=sum(mut),neither=sum(!ctrl & !mut),
             previous_mutant=sum(old),previous_neither=sum(!ctrl & !old))
}))
print(overlaps)
fwrite(overlaps,file.path(out,"peak_provenance.tsv"),sep="\t")
control_sizes <- data.table(peak_source=controls,n_peaks=lengths(individual[controls]),
                             hits=colSums(membership$K119ub_ctrl[,controls]))
fwrite(control_sizes,file.path(out,"control_sources.tsv"),sep="\t")
# Count covered bases after taking the union within each preparation.
# Coverage multiplicity therefore equals the number of distinct libraries.
merged <- unlist(GenomicRanges::GRangesList(lapply(individual[controls],GenomicRanges::reduce)),
                 use.names=FALSE)
counts <- GenomicRanges::coverage(merged)
bp <- data.table(consensus=sum(IRanges::width(targets$K119ub_ctrl)),
                 union=sum(sum(counts>=1L)),two_or_more=sum(sum(counts>=2L)))
print(bp)
fwrite(bp,file.path(out,"control_bp.tsv"),sep="\t")

# 24k.2  Rebuild quiet with one control source at a time ----
# Hold all other marks fixed. A bin is quiet if readable and more than
# 100 bins from the core. Padding a BED interval by 5,000 bases gives
# the same 50 bp test as extending the painted core by 100 bins.
ordinary <- c("K27me3","K4me3","K27ac","ATAC")
other <- rbindlist(lapply(file.path(epi,paste0(ordinary,"_ctrl.bed")),read_bed))
sources <- setNames(lapply(file.path(subtracted,controls),read_bed),controls)
sources$CONSENSUS_K119ub_ctrl <- read_bed(file.path(epi,"K119ub_ctrl.bed"))
padded <- function(d,chr,n) {
  intervals <- d[chrom==chr,.(start=pmax(0L,start-5000L),end=end+5000L)]
  overlap_bins(intervals,n)
}
collected <- list()
for (chr in mouse_autosomes) {
  lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  n <- length(lab)
  outside <- lab<7L & !padded(other,chr,n)
  mid <- vapply(catalog$srr,function(id) readRDS(file.path(midpoints,paste0(id,"_",chr,".rds"))),integer(n))
  total <- colSums(mid[lab<7L,,drop=FALSE])
  old <- colSums(mid[lab<=1L,,drop=FALSE])
  domain <- colSums(mid[lab==6L,,drop=FALSE])
  for (k in names(sources)) {
    quiet <- outside & !padded(sources[[k]],chr,n)
    if (k=="CONSENSUS_K119ub_ctrl") stopifnot(identical(quiet,lab<=1L))
    collected[[paste(k,chr)]] <- data.table(peak_source=k,chrom=chr,lib=catalog$lib,
        outcome_date=catalog$date,genotype=catalog$genotype,bins=sum(quiet),
        count=colSums(mid[quiet,,drop=FALSE]),old,domain,total)
  }
  cat(format(Sys.time()),chr,"checked all quiet bins\n")
  rm(mid)
  gc()
}
grid <- rbindlist(collected)
write_precise(grid,file.path(out,"quiet_by_chromosome.tsv.gz"))
by_date <- grid[,.(count=sum(count),old=sum(old),domain=sum(domain),total=sum(total)),
                by=.(peak_source,outcome_date,genotype)]
quiet_size <- grid[,.(bins=sum(bins)),by=.(peak_source,lib)][lib==catalog$lib[1L]]
shift_log <- function(x,depth,group) {
  share <- x/depth
  log2(share[group=="mut"]/share[group=="ctrl"])
}
effects <- by_date[,.(quiet_shift=shift_log(count,total,genotype),
                      me3_shift=shift_log(domain,total,genotype),
                      orig_label_quiet_shift=shift_log(old,total,genotype)),by=.(peak_source,outcome_date)]
effects[,quiet_mb:=quiet_size$bins[match(peak_source,quiet_size$peak_source)]*50/1e6]
effects[,source_date:=as.character(as.Date(substr(peak_source,1,6),format="%y%m%d"))]
effects[is.na(source_date),source_date:="all6"]
effects[,relation:=fcase(source_date=="all6","consensus_all6",source_date==outcome_date,"in_sample",
                         default="out_of_sample")]
effects[,me3_minus_quiet:=me3_shift-quiet_shift]
summary <- effects[,.(n=.N,quiet_shift=mean(quiet_shift),me3_minus_quiet=mean(me3_minus_quiet),
                      quiet_mb=mean(quiet_mb)),by=.(outcome_date,relation)]
print(summary)
write_precise(effects,file.path(out,"quiet_selection_bias.tsv"))
write_precise(summary,file.path(out,"quiet_selection_bias_summary.tsv"))

# 24k.3  Predict the six shared-date cells from the other 18 ----
# Larger source peak sets shrink the quiet territory. Estimate a separate
# level for each source and date before looking for an in-sample excess.
crossed <- effects[relation!="consensus_all6"]
design <- model.matrix(~0+peak_source+outcome_date,crossed)
train <- crossed$relation=="out_of_sample"
model <- lm.fit(design[train,],crossed$quiet_shift[train])
stopifnot(model$rank==ncol(design))
crossed[,pred:=as.numeric(design%*%model$coefficients)]
crossed[,resid:=quiet_shift-pred]
print(crossed[,.(n=.N,mean=mean(resid),sd=sd(resid),minimum=min(resid),maximum=max(resid)),by=relation])
saveRDS(list(matrix=design,train=train,coefficients=model$coefficients),file.path(out,"selection_model.rds"))
write_precise(crossed,file.path(out,"selection_interaction.tsv"))
cat("Saved peak-list membership and selection checks in",out,"\n")
