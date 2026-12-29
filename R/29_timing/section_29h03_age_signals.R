# 29_timing/section_29h03_age_signals.R
# How do the library identities and windows correspond across ages?
# Unit    one H3K27me3 library, summit, regional window and fragment definition
# Inputs  29h01 track order, 03b panels, 29b3 rings and 29c11 paired-fragment matrices
# Outputs 29_timing/tables/ signal arrays and region-specific denominator masks
# From research/R in mariner_env run
# Rscript 29_timing/section_29h03_age_signals.R

library(data.table)
setDTthreads(1L)
source("29_timing/age_panels.R")
out <- file.path(timing_root,"signals")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
d <- timing_cohort()
tracks <- setNames(lapply(age_labels,age_tracks),age_labels)
measurements <- list(P12=list(),adult=list())

# 29h03.1  Match sample-level signals by exact assay and coordinate ----
# Plotted signal is a mean on the original laboratory scale.
# The four summit definitions include the full H2AK119ub peak,
# 4,001 bp local, 1,001 bp near and 401 bp core windows.
for (name in c("body","local","near","core")) {
  panel <- as.data.table(read_panel("ub",name))
  i <- match(d$row,panel$row)
  stopifnot(!anyNA(i),identical(d$center,panel$center[i]),identical(d$chrom,panel$chrom[i]))
  for (age in age_labels) {
    x <- as.matrix(panel[i,tracks[[age]],with=FALSE])
    rownames(x) <- d$landmark
    measurements[[age]][[name]] <- x
  }
}
outer <- flank_table(use="all",fields=unlist(tracks,use.names=FALSE))
outer <- outer[match(d$landmark,landmark)]
stopifnot(identical(outer$landmark,d$landmark))
for (age in age_labels) {
  x <- as.matrix(outer[,tracks[[age]],with=FALSE])
  rownames(x) <- d$landmark
  measurements[[age]]$outer <- x
}
print(measurements$P12$local[1:3,])
print(measurements$adult$local[1:3,])
saveRDS(list(signal=measurements,clean=outer$adequate,pseudo=1),file.path(out,"plot.rds"))

# 29h03.2  Keep 2–10 kb raw flanks distinct from 11–50 kb plotted flanks ----
# Calculate raw CPM from a library's complete autosomal depth under
# that filter. Subtraction of a central interval is possible only
# when the fragment is counted by its midpoint.
sources <- list(P12=fragment_panel("early",d),adult=fragment_panel("adult",d))
stopifnot(identical(sources$P12$wide_clean,sources$adult$wide_clean))
clean <- sources$P12$wide_clean
for (method in modes) {
  measurements <- list(P12=list(),adult=list())
  areas <- c("local","body","core","near","flank")
  if (method=="overlap") areas <- setdiff(areas,"flank")
  for (name in areas) {
    for (age in age_labels) {
      values <- window_counts(sources[[age]],method,name)
      stopifnot(identical(rownames(values$cpm),d$landmark))
      measurements[[age]][[name]] <- values$cpm
    }
  }
  saveRDS(list(signal=measurements,clean=clean,pseudo=.25),file.path(out,paste0(method,".rds")))
}
denominators <- data.table(landmark=d$landmark,plot_outer=outer$adequate,raw_flank=clean)
print(denominators[,.N,by=.(plot_outer,raw_flank)])
write_precise(denominators,file.path(timing_root,"timing_masks.tsv.gz"))
cat("Saved age-specific measurements for",nrow(d),"summits under",out,"\n")
