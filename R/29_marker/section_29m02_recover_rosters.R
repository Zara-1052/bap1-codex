# 29_marker/section_29m02_recover_rosters.R
# Which adult libraries support the archived peaks in each genotype?
# Unit    One library subset, support cutoff and minimum width per peak list.
# Inputs  29m01 roster and reported regions, individual and archived BEDs.
# Outputs 29_marker/tables/marker_reconstruction* and marker_regions_checked.tsv.gz.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m02_recover_rosters.R

library(data.table)
setDTthreads(1L)
source("29_marker/peak_support.R")
out <- "29_marker/tables"
regions <- fread(file.path(out,"marker_regions.tsv.gz"),na.strings="NA")
roster <- fread(file.path(out,"peak_roster.tsv"))

# 29m02.1  Inspect a single unsuffixed H2AK119ub control peak ----
# The first audit found that many peaks lack two-file support. Does
# the situation change if the libraries or the support rule change?
control <- read_panel(roster,"ub","ctrl")
control_grid <- membership_grid(control$libraries)
control_peaks <- control$archived[chrom %in% autos]
example <- control_peaks[1L]
adjacent <- which(control_grid$edges$chrom==example$chrom &
                  control_grid$edges$position>=example$start &
                  control_grid$edges$position<=example$end)
print(example)
print(head(cbind(control_grid$edges[adjacent],control_grid$observed[adjacent,,drop=FALSE])))

# 29m02.2  Search the full library set or each of 63 H2AK119ub subsets ----
# A missed or an extra interval scores one error. A boundary shift
# produces one of each. Break ties first at smaller width and then
# smaller support cutoffs. A good match is compatible with a rule,
# without establishing which generating command was actually run.
tables <- closest <- settings <- list()
for (tag in names(mark_files)) for (gt in genotypes) {
  panel <- read_panel(roster,tag,gt)
  grid <- membership_grid(panel$libraries)
  target <- panel$archived[chrom %in% autos]
  tests <- scan_support(grid,target,tag)
  tests[,mark:=tag]
  tests[,condition:=gt]
  name <- paste(tag,gt,sep="_")
  tables[[name]] <- tests
  closest[[name]] <- head(tests[order(errors,minimum,threshold)],5L)
  print(closest[[name]][1L])
  # Independent endpoint totals from 29a7 and per-library grid results
  # must give exactly the same reconstructed coordinates at 150 bp.
  all_rows <- seq_len(nrow(panel$records))
  two_files <- supported_peaks(grid,all_rows,2L,150L)
  direct <- shared_bases(panel$libraries,2L)[chrom %in% autos]
  stopifnot(nrow(two_files)==nrow(direct),all(posted(two_files,direct)))
  settings[[name]] <- data.table(mark=tag,condition=gt,sheet=panel$records$sheet[1L],
    replicate_order=paste(panel$records$Replicate,collapse=","),
    paths=paste(panel$records$Peaks,collapse="|"),original=nrow(target),
    exact_bedtools=nrow(two_files),min_width=min(panel$archived$end-panel$archived$start))

  # Keep both pilot cutoffs for H2AK119ub, before any mask. The second
  # used width >200, one base stricter than the final inclusive cutoff.
  if (tag=="ub") {
    regions <- cbind(regions,covered_loci(regions,two_files,paste0("ub6_",gt)),
                     covered_loci(regions,two_files[end-start>=201L],paste0("ub6_long_",gt)))
  }
}
for (gt in genotypes) for (ub_set in c("ub6","ub6_long")) {
  tracks <- paste(c("adult","ac",ub_set),gt,sep="_")
  regions <- cbind(regions,three_marks(regions,paste(ub_set,gt,sep="_"),tracks))
}
results <- rbindlist(tables)
write_precise(results,file.path(out,"marker_reconstruction.tsv"))
write_precise(rbindlist(closest),file.path(out,"marker_reconstruction_best.tsv"))
write_precise(rbindlist(settings),file.path(out,"marker_reconstruction_inputs.tsv"))
write_precise(regions,file.path(out,"marker_regions_checked.tsv.gz"))
cat("Saved",nrow(results),"tests,",sum(results$errors==0L),"exact before masks in",out,"\n")
