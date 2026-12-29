# 29_visibility/section_29v01_summit_visibility.R
# Could unequal mappability affect the comparison of active H2AK119ub gain sites?
# Unit    a possible fragment midpoint in the 4,001 bp window centered on a summit
# Inputs  29w03 summit windows, 27f newly masked intervals and 04 chromosome lengths
# Outputs 29_visibility/tables/ visibility_summit.tsv.gz and summit_counts.tsv.gz
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v01_summit_visibility.R

library(data.table)
setDTthreads(1L)
source("29_visibility/visibility.R")
out <- visibility_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
path <- "29_polycomb/tables/window_rna/mask_windows.tsv.gz"
d <- fread(path)[panel=="summit"]
setnames(d,"key","landmark")
stopifnot(!anyDuplicated(d$landmark),all(d$end-d$start==4001L),all(d$bp==4001L))

# 29v01.1  Compare continuous unmasked spans to the overall fraction ----
# Two windows with equal total masked bases can differ sharply
# around the midpoint. Count unmasked runs and the length of the
# run containing the middle base before dividing by 4,001.
result <- window_visibility(d)
stopifnot(all(result$raw$masked==d$masked))
measurements <- cbind(d,result$score)
print(measurements[1:4,.(landmark,masked,fraction,clear_mid,clear_max,interruptions)])

# 29v01.2  Check the two ends of each possible 180 or 350 bp fragment ----
# The earlier counting rule uses the base left of center in an
# even-length fragment. A mate can extend outside the measurement
# window. Keep 200 bases of padding at both boundaries for this test.
print(measurements[,.(summits=.N,no_mask=sum(masked==0L),
   both180=sum(usable180==1),both350=sum(usable350==1))])
write_precise(cbind(d[,.(landmark)],result$raw),file.path(out,"summit_counts.tsv.gz"))
write_precise(measurements,file.path(out,"visibility_summit.tsv.gz"))
cat("Saved",nrow(measurements),"summit visibility scores in",out,"\n")
