# 23_peak_coordinates/section_23co02_active_territory.R
# How often does a reassigned bin change an active segment or its matched comparator?
# Unit    the overlapping part of two active segments, in 50 bp bins
# Inputs  23a–h profiles, assignments and weights from both start conventions
# Outputs active segments, runs and affected strata, with total comparator mass reassigned
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co02_active_territory.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "23_active_domains"
original <- file.path(study,"tables")
revised <- file.path(out,study)

# 23co02.1  Use shared chromosomal positions, since segment IDs change ----
# A 50 bp bin can change label, move to a different run or do both.
# A neighboring segment can be shortened without a single label change
# inside the retained part. Compare the full spans and the actual labels.
old <- readRDS(file.path(original,"profiles/pair1.rds"))
new <- readRDS(file.path(revised,"profiles/pair1.rds"))
pieces <- common_territory(old,new)
pieces[,changed_label:=old_label!=new_label]
print(head(pieces[changed_label==TRUE]))
print(pieces[,.(pieces=.N,bins=sum(bins)),by=.(changed_label,same_bounds)])
write_precise(pieces,file.path(summary_dir,"active_segments.tsv.gz"))

# The alternative unit joins consecutive active bins even when their
# H3K27ac peak indicator changes. Exclude pooled inactive cells here.
active_runs <- function(folder) {
  runs <- readRDS(file.path(folder,"runs/units.rds"))
  runs[kind=="active_run",.(chrom=paste0("chr",chrom),b0,b1,seg=unit,ovl)]
}
runs <- common_territory(active_runs(original),active_runs(revised))
cat("Active bins with different calls in the longer runs",runs[old_label!=new_label,sum(bins)],"\n")
write_precise(runs,file.path(summary_dir,"active_runs.tsv.gz"))

# 23co02.2  Do previously unaffected sites move to a different quintile? ----
# Holding a binned position fixed does not hold the segment-level
# measurement fixed. Recomputing quintiles can also change a cut point.
strata_a <- fread(file.path(original,"strata_membership.tsv.gz"))
strata_b <- fread(file.path(revised,"strata_membership.tsv.gz"))
strata <- list()
for (p in 1:4) {
  a <- strata_a[pair==p]
  b <- strata_b[pair==p]
  i <- match(pieces$old_id,a$seg)
  j <- match(pieces$new_id,b$seg)
  stopifnot(!anyNA(i),!anyNA(j),!anyDuplicated(a$seg),!anyDuplicated(b$seg))
  cells <- cbind(pieces,pair=p,old_ub=a$ub_q[i],new_ub=b$ub_q[j],
       old_ac=a$ac_q[i],new_ac=b$ac_q[j],old_bin=a$ac_bin[i],new_bin=b$ac_bin[j])
  strata[[p]] <- cells[old_ub!=new_ub | old_ac!=new_ac | old_bin!=new_bin]
}
moved <- rbindlist(strata)
print(moved[,.(ub_quintile=sum(bins[old_ub!=new_ub]),ac_quintile=sum(bins[old_ac!=new_ac]),
               ac_threshold=sum(bins[old_bin!=new_bin])),by=.(pair,same_bounds)])
write_precise(moved,file.path(summary_dir,"active_changed_strata.tsv.gz"))

# 23co02.3  What share of the comparator distribution moved? ----
# Spread each segment's fitted mass uniformly over its bins. Under
# coarsening, mass is measured in focal bins. Normalize to one so that
# half the absolute difference measures the share redistributed across
# the common grid for either method.
mass_on_grid <- function(folder,file,segments,id) {
  matched <- readRDS(file.path(folder,file))
  if (is.data.frame(matched$comparison)) {
    seg <- matched$comparison$seg
    mass <- matched$comparison$territory_mass
  } else {
    seg <- matched$comparison
    mass <- matched$mass
  }
  width <- segments$n_bins[match(seg,segments$seg)]
  stopifnot(!anyNA(width),!anyDuplicated(seg),sum(mass)>0)
  per_bin <- (mass/sum(mass))/width
  value <- per_bin[match(id,seg)]
  value[is.na(value)] <- 0
  stopifnot(abs(sum(value*pieces$bins)-1)<1e-10)
  data.table(focal=id %in% matched$focal,comparator=id %in% seg,per_bin=value)
}
example <- "weights/1_active_none_ebal.rds"
a <- mass_on_grid(original,example,old,pieces$old_id)
b <- mass_on_grid(revised,example,new,pieces$new_id)
print(head(cbind(pieces,as_read=a$per_bin,workbook=b$per_bin)[order(-abs(as_read-workbook))]))
fits <- list.files(original,pattern="[.]rds$",recursive=TRUE)
fits <- grep("^(historical/)?(weights|converse_weights)/",fits,value=TRUE)
impact <- rbindlist(lapply(fits,function(file) {
  a <- mass_on_grid(original,file,old,pieces$old_id)
  b <- mass_on_grid(revised,file,new,pieces$new_id)
  data.table(fit=file,changed_focal_bins=sum(pieces$bins[a$focal!=b$focal]),
             changed_comparator_bins=sum(pieces$bins[a$comparator!=b$comparator]),
             changed_nonzero_bins=sum(pieces$bins[(a$per_bin>0)!=(b$per_bin>0)]),
             mass_redistributed=sum(abs(a$per_bin-b$per_bin)*pieces$bins)/2)
}))
print(head(impact[order(-mass_redistributed)]))
write_precise(impact,file.path(summary_dir,"active_weight_changes.tsv"))
cat("Saved active interval, group and weight changes in",summary_dir,"\n")
