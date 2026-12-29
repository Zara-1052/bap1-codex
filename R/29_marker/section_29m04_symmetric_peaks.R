# 29_marker/section_29m04_symmetric_peaks.R
# Can a single symmetric definition replace the asymmetric adult peak files?
# Unit    A merged peak and its overlap with each H3K27me1 region, per genotype.
# Inputs  29m01 roster, 29m02 coverage, 29m03 rosters, Cre and gap masks from 29c04.
# Outputs 29_marker/tables/marker_consensus_recovery.tsv,
#         marker_same_threshold.bed.tsv.gz and marker_recovered.tsv.gz.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m04_symmetric_peaks.R

library(data.table)
setDTthreads(1L)
source("29_marker/peak_coverage.R")
out <- "29_marker/tables"
roster <- fread(file.path(out,"peak_roster.tsv"))
regions <- fread(file.path(out,"marker_regions_checked.tsv.gz"),na.strings="NA")
rules <- fread(file.path(out,"marker_interval_sizes.tsv"))
files <- fread(file.path(out,"marker_region_sources.tsv"))
mask_files <- fread("29_coding/tables/h3k27me1_masks.tsv")[key %in% c("cre_mask","gap")]
stopifnot(all(fingerprint(files$path)==files$sha),all(fingerprint(mask_files$path)==mask_files$sha))
masks <- readRDS("29_coding/tables/masks.rds")

# 29m04.1  Reconstruct the archived rosters without the subset search ----
# Use the independent event counts of 29a7, except that the unsuffixed
# H2AK119ub control set permits the union of two files without a length
# filter. The Cre artifact and gap masks remove entire merged peaks.
unmasked <- function(peaks,min_bp) {
  use <- peaks$end-peaks$start>=min_bp & touching(peaks,masks$cre_mask)==0L &
         touching(peaks,masks$gap)==0L
  peaks[use][order(chrom,start,end)]
}
rebuild <- function(panel,rule) {
  ids <- as.integer(strsplit(rule$selected_reps,",",fixed=TRUE)[[1L]])
  rows <- match(ids,panel$records$Replicate)
  stopifnot(!anyNA(rows),!anyDuplicated(rows))
  selected <- panel$libraries[rows]
  if (rule$threshold==1L) {
    proposed <- joint_spans(rbindlist(selected))
    min_bp <- 1L
  } else {
    stopifnot(rule$threshold==2L)
    proposed <- shared_bases(selected,2L)
    min_bp <- 200L
  }
  rebuilt <- unmasked(proposed,min_bp)
  # Check the complete coordinates in both directions and preserve the
  # residual non-autosomal intervals separately from the tested panel.
  ref <- panel$archived
  extra <- rebuilt[!posted(rebuilt,ref)]
  missed <- ref[!posted(ref,rebuilt)]
  differences <- rbindlist(list(extra=extra,missed=missed),idcol="status")
  differences[,mark:=rule$mark]
  differences[,group:=rule$condition]
  comparisons <- rbindlist(lapply(c("autosomes","all_contigs"),function(genome) {
    candidate <- if (genome=="autosomes") rebuilt[chrom %in% autos] else rebuilt
    reference <- if (genome=="autosomes") ref[chrom %in% autos] else ref
    same <- posted(candidate,reference)
    data.table(mark=rule$mark,group=rule$condition,chromosomes=genome,
      replicates=rule$selected_reps,threshold=rule$threshold,minimum_bp=min_bp,
      rebuilt=nrow(candidate),reported=nrow(reference),exact=sum(same),
      extra=sum(!same),missed=nrow(reference)-sum(same))
  }))
  list(comparisons=comparisons,differences=differences)
}
ub_control <- read_panel(roster,"ub","ctrl")
rule <- rules[mark=="ub" & condition=="ctrl"]
print(rebuild(ub_control,rule)$comparisons)

# 29m04.2  Apply >=2 libraries, >=200 bp and the same two masks in each arm ----
# Use the entire relevant sheet, including all six H2AK119ub libraries
# in the primary comparison. Keep the four-file v3 alternative separate.
audit <- equal <- deviations <- list()
for (tag in names(mark_files)) for (gt in genotypes) {
  name <- paste(tag,gt,sep="_")
  panel <- read_panel(roster,tag,gt)
  historical <- rebuild(panel,rules[mark==tag & condition==gt])
  audit[[name]] <- historical$comparisons
  deviations[[name]] <- historical$differences
  common <- unmasked(shared_bases(panel$libraries,2L),200L)[chrom %in% autos]
  prefix <- paste0("same_",name)
  regions <- cbind(regions,covered_loci(regions,common,prefix))
  equal[[name]] <- common[,.(chrom,start,end,mark=tag,group=gt)]
  cat(name,nrow(common),"consensus peaks under common thresholds\n")
}
for (gt in genotypes) {
  fields <- paste("same",c("adult","ac","ub"),gt,sep="_")
  regions <- cbind(regions,three_marks(regions,paste0("same_",gt),fields))
}
recovery <- rbindlist(audit)
discrepancies <- rbindlist(deviations)
print(recovery)
if (any(discrepancies$chrom %in% autos)) {
  print(head(discrepancies[chrom %in% autos]))
  stop("Inspect unmatched autosomal peaks")
}

# 29m04.3  Distinguish the presence of a peak from its fractional coverage ----
# A single shared base suffices for any. For each genotype we also
# ask how often all three marks stay below 10% coverage individually.
print(regions[,.(n=.N,me3=sum(same_adult_mut_any),ac=sum(same_ac_mut_any),
                 ub=sum(same_ub_mut_any),none=sum(same_mut_none),
                 sparse=sum(same_mut_all_below_10pct)),by=class])
print(regions[M25_gene=="Reck",.(id,same_adult_mut_fraction,same_ac_mut_fraction,
                                  same_ub_mut_fraction,ub_mut_fraction,ub4_mut_fraction)])
write_precise(recovery,file.path(out,"marker_consensus_recovery.tsv"))
write_precise(discrepancies,file.path(out,"unmatched_peaks.tsv"))
write_precise(rbindlist(equal),file.path(out,"marker_same_threshold.bed.tsv.gz"))
write_precise(regions,file.path(out,"marker_recovered.tsv.gz"))
cat("Saved the symmetric peak definitions for both genotypes in",out,"\n")
