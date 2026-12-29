# Rscript verification/chromatin/check_24ab.R from research/R
# Require exact bin percentiles, label assignments, historical float32
# accumulations and date keys. The double class sums allow 1e-12 relative
# for reductions over >10 million signal values. The reported other-mark
# pooled effects were rounded to 0.001. Compare log ratios to 1e-11.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables"
ref <- "../investigations/ub_composition/results"
for (old in c(TRUE,FALSE)) {
  target <- if (old) file.path(out,"historical") else out
  source <- if (old) file.path(ref,"superseded") else ref
  label <- if (old) "historical" else "corrected"
  suffix <- if (old) ".float32_swapped.tsv" else ".tsv"
  for (name in c("p99_other_marks","p99_other_marks_offsets")) {
    prev <- file.path(source,paste0(name,suffix))
    current <- file.path(target,paste0(name,".tsv"))
    if (endsWith(name,"offsets")) {
      compare_tables(paste0("24a_offsets_",label),current,prev,c("mark","date"),"offset",atol=1e-11)
    } else {
      compare_tables(paste0("24a_tracks_",label),current,prev,c("mark","track"),
                     if(old)character() else "readable_total",rtol=1e-12)
    }
  }
}
for (tag in c("lab_scale_class_sums","lab_scale_other_marks_sums")) {
  f <- paste0(tag,".tsv")
  a <- fread(file.path(out,f),integer64="double")
  fields <- setdiff(names(a),c("lib","genotype","date","mark"))
  compare_tables(paste0("24b_",tag),a,file.path(ref,f),"lib",fields,rtol=1e-12)
}
compare_tables("24b_effects",file.path(out,"lab_scale_effects.tsv"),file.path(ref,"lab_scale_effects.tsv"),
               c("date","class"),c("lab_scale","share_scale"),atol=1e-11)
compare_tables("24b_other",file.path(out,"lab_scale_other_marks.tsv"),file.path(ref,"lab_scale_other_marks.tsv"),
               c("mark","class"),c("lab_scale_pooled","share_scale_pooled"),atol=.000500001)
