# Compare measurements directly. Single-precision values were printed
# with the shortest representation and are recast for exact comparison.
# For double interval means allow 1e-11 absolute plus 2e-13 relative for
# reduction order. Printed eight-digit fields must preserve that precision.
source("verification/contacts/compare.R")
source("shared/measurements.R")
source("29_polycomb/landmark_signals.R")
out <- "29_contacts/tables"
original <- "../investigations/polycomb/results"
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")$track
checks <- list()
for (name in c("zic_tracks","zic_profiles","zic_summit_libraries")) {
  a <- readRDS(file.path(out,paste0(name,".rds")))
  b <- fread(file.path(original,paste0(name,".tsv.gz")),na.strings="NA")
  if (!setequal(names(a),names(b))) {
    print(setdiff(names(a),names(b)))
    print(setdiff(names(b),names(a)))
    stop("Field mismatch in ",name)
  }
  single <- switch(name,zic_tracks=dna_fields,zic_profiles=names(b)[-(1:10)],
                   zic_summit_libraries=c(tracks,dna_fields))
  for (field in single) b[[field]] <- float32(b[[field]])
  fixed <- c(single,"row","source_row","start","end","center","nref","ncg","tss_dist","tss_dist_coding")
  checks[[name]] <- check_columns(a,b,name,tolerance=1e-11,relative=2e-13,exact=fixed)
}
for (age in c("P13","adult")) {
  name <- paste0("zic_pc1_",age,".tsv")
  checks[[name]] <- check_columns(fread(file.path(out,name)),fread(file.path(original,name)),
                      name,tolerance=1e-14,exact=c("start","end"))
}
a <- fread(file.path(out,"zic_summits.tsv"),na.strings=c("NA",""))
b <- fread(file.path(original,"zic_summits.tsv"),na.strings=c("NA",""))
stopifnot(identical(names(a),names(b)))
profile <- readRDS(file.path(out,"zic_profiles.rds"))
joint <- names(fread("29_joint/tables/joint_sites_all.tsv.gz",nrows=1L))
single <- setdiff(names(profile)[-(1:10)],joint)
for (field in single) b[[field]] <- float32(b[[field]])
checks$summits <- check_columns(a,b,"select and annotate",exact=c(single,"n_contacts","n_marked_contacts","center","early","k36"),
                        tolerance=1e-13,relative=1e-14)
write_comparisons(checks,"29z1213.tsv")
