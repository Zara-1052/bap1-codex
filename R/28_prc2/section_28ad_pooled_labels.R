# 28_prc2/section_28ad_pooled_labels.R
# How much floxed-core signal did each numbered 260522 group have?
# Unit: a track, then all four antibody names sharing one label.
# Inputs: 28aa track files and labels, 63a–e independent calibration
# from the matching BigWigs. No genotype reassignment is made here.
# Outputs: tables/marker_libraries.tsv, marker_groups.tsv and the
# sensitivity to including the proximal promoter in the flanks.
# Working directory: research/R
# Rscript 28_prc2/section_28ad_pooled_labels.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- "28_prc2/tables"
identity <- "63_chromatin_identity/tables"
labels <- fread(file.path(root,"libraries.tsv"),colClasses=list(character="preparation"))[preparation=="260522"]
tracks <- fread(file.path(identity,"libraries.tsv"),colClasses=list(character="batch"))[
                  batch=="260522" & source=="bigwig"]
calibrated <- fread(file.path(identity,"bigwig_calibrated.tsv"),colClasses=list(character="batch"))[
                  batch=="260522"]

# 28ad.1  Use the exact BigWig path as the key for sample identity ----
# A second independently transcribed run table makes it possible to
# check each label and index before combining marker measurements.
stopifnot(!anyDuplicated(labels$file),!anyDuplicated(tracks$path),!anyDuplicated(calibrated$library))
position <- match(labels$file,tracks$path)
if (anyNA(position)) {
  print(labels[is.na(position)])
  stop("No matching genotype source for a May track")
}
labels[,source_id:=tracks$library[position]]
stopifnot(all(labels$genotype==tracks$label[position]),all(labels$number==tracks$rep[position]))
k <- match(labels$source_id,calibrated$library)
stopifnot(!anyNA(k),all(labels$antibody==calibrated$mark[k]))
markers <- cbind(labels,calibrated[k,.(conversion,core,Ldist,prom,R,flank_A,flank_B)])
stopifnot(all(markers$flank_A==markers$Ldist+markers$prom+markers$R),
          all(markers$flank_B==markers$Ldist+markers$R))
print(markers[,.(antibody,animal,conversion,core,flank_A,flank_B)])

# 28ad.2  The earlier report used the full 20 kb flanking interval ----
# The four records may derive from one animal, but the available labels
# alone do not demonstrate that. These values are rounded depth-based
# approximations. They are not independent fragment or animal counts.
groups <- markers[,.(libraries=.N,core=sum(core),flank_A=sum(flank_A),flank_B=sum(flank_B),
              promoter=sum(prom)),by=.(genotype,animal,number)]
stopifnot(all(groups$libraries==4L))
groups[,c("ratio_A","ratio_B"):=list(core/flank_A,core/flank_B)]
print(groups)
write_precise(markers,file.path(root,"marker_libraries.tsv"))
write_precise(groups,file.path(root,"marker_groups.tsv"))
cat("Saved individual and pooled marker evidence in",root,"\n")
