# 29_contacts/section_29z17_external_sites.R
# Do the two H3K27me3 acquisitions coincide with accessible sites or sites of Zic binding?
# Unit    an individual published peak, a lab consensus region or a candidate summit
# Inputs  41e Minto and Frank features, 42a–c cell-state atlas, 03a peaks and Epi BEDs
# Outputs 29_contacts/tables/ zic_gc_atlas.tsv.gz, zic_external_nearest.tsv and local assay panels
# Working directory research/R
# Rscript 29_contacts/section_29z17_external_sites.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_regions.R")
development <- "41_development/tables"
atlas <- "42_lineage/tables"
landmarks <- as.data.table(readRDS(file.path(atlas,"anchors.rds")))
activity <- as.data.table(readRDS(file.path(atlas,"gc_cpm.rds")))
frank <- as.data.table(readRDS(file.path(development,"frank/anchors.rds")))
minto <- as.data.table(readRDS(file.path(development,"zic/anchors.rds")))
consensus <- anchor_paths()

# 29z17.1  Match cell-state measurements by the complete atlas row ID ----
# Mapped coordinates start at zero in this table. Every local atlas
# peak retains its CPM in each measured sample and the unweighted
# sample mean for each reference cell state.
stopifnot(identical(landmarks$order,activity$order),!anyDuplicated(landmarks$order))
local <- local_rows(landmarks)
sample_values <- activity[match(local$order,order),!"order"]
stopifnot(all(is.finite(as.matrix(sample_values))))
states <- sub("^[^:]+:","",names(sample_values))
labels <- sort(unique(states),method="radix")
for (state in labels) {
  columns <- which(states==state)
  sample_values[,(state):=rowMeans(sample_values[,columns,with=FALSE])]
}
atlas_peaks <- cbind(local,sample_values)
frank_peaks <- local_rows(frank)
minto_peaks <- local_rows(minto)
# Preserve the nine-digit handoff used for the Frank activity columns.
for (name in grep("_r[0-9]+$",names(frank_peaks),value=TRUE)) {
  frank_peaks[,(name):=as.numeric(sprintf("%.9g",get(name)))]
}
write_precise(atlas_peaks,file.path(zic_root,"zic_gc_atlas.tsv.gz"))
write_precise(frank_peaks,file.path(zic_root,"zic_frank.tsv.gz"))
write_precise(minto_peaks,file.path(zic_root,"zic_minto.tsv.gz"))

# 29z17.2  Nearest does not imply overlap ----
# For each external source retain both the signed difference of the
# two centers and the exact number of features containing that base.
# A positive distance puts the public feature farther along chr9.
panels <- list(atlas=atlas_peaks,Frank=frank_peaks,Minto=minto_peaks)
print(vapply(panels,nrow,1L))
nearest <- list()
for (region_name in names(centers)) for (label in names(panels)) {
  point <- centers[[region_name]]
  features <- panels[[label]]
  i <- which.min(abs(features$center-point))
  closest <- features[i]
  hits <- sum(features$start<=point & features$end>point)
  value <- function(field) if (field %in% names(closest)) closest[[field]] else NA_character_
  nearest[[paste(label,region_name)]] <- data.table(region=region_name,center=point,panel=label,hits=hits,
      nearest_start=closest$start,nearest_end=closest$end,signed_distance_to_nearest_center=closest$center-point,
      predicted_target=value("target"),cell_state=value("ref_type"),zic_class=value("zic_class"),
      ac_class=value("ac_class"),dhs_class=value("dhs_class"))
}
matches <- rbindlist(nearest)
print(matches[region %in% c("PeakA","PeakB")])
write_precise(matches,file.path(zic_root,"zic_external_nearest.tsv"))

# 29z17.3  Keep individual lab peak calls and consensus BEDs separate ----
# A change at an existing peak is distinct from an exact summit being
# newly covered by the mutant consensus. Include the full region of
# each peak that intersects the displayed interval.
for (name in c("ring","ub","ac","me3","atac")) {
  x <- fread(file.path("03_regions/tables",paste0(name,".tsv.gz")),na.strings="NA")
  peaks <- local_rows(x)
  write_precise(peaks,file.path(zic_root,paste0("zic_peaks_",name,".tsv")))
  cat(name,nrow(peaks),"local DiffBind calls\n")
}
for (name in c("epi_me3","epi_me3_mut","P12_me3","epi_ac","epi_ac_mut","P12_ac")) {
  peaks <- local_rows(read_intervals(consensus[[name]]))
  fwrite(peaks,file.path(zic_root,paste0("zic_",name,".tsv")),sep="\t")
  cat(name,nrow(peaks),"local consensus intervals\n")
}
cat("Saved annotated lab and public peaks in",zic_root,"\n")
