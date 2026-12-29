# verification/chromatin/check_23co08.R
# Run from research/R with Rscript verification/chromatin/check_23co08.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"
a <- "24_normalization/tables"
b <- file.path(corrections,"24_normalization")
marks <- c("H2AK119ub","H3K27ac","H3K27me3")

# Exact export identities where the calculation is unaffected. Otherwise
# compare all fields on stable keys. Recompute the 95% date intervals and
# the display labels independently. Use 1e-12 absolute for t limits and
# log2 sums to cover only floating reduction and decimal input rounding.
ids <- list(adult_offset_consistency=c("mark","method"),adult_offsets_by_date=c("mark","method","unit"),
  adult_offsets_wide="method",class_effects_by_unit=c("cls","unit","system","mark","method"),
  class_effects_summary=c("system","mark","method"),cross_mark_shared_dates=c("date","method"),
  ecoli_vs_methods="method",corrected_peak_calls=c("mark","version","design"),
  date_intervals=c("mark","method"),depth_stability_by_unit=c("method","unit","seed"),
  depth_stability_summary="method",depth_vs_diffbind_labels=c("lab","edgeR_depth","mark"),
  duplicate_spread=c("mark","method"),MARK_model_changes=c("mark","method","design"),
  calls_by_mark=c("mark","method","design"),
  class_changes=c("release","system","mark","method","unit","cls"),
  genotype_offsets_by_unit=c("system","mark","method","unit"),
  genotype_offsets_summary=c("system","mark","method"),library_scales="name",
  peak_calls_MARK=c("mark","method","design"),"plot/adult"=c("mark","method","unit"),
  "plot/classes"=c("method","class"),"plot/date_means"=c("mark","method"),
  "plot/method_calls"=c("method","direction"),"plot/reference_positions"=c("mark","method","design"),
  "plot/sweep"=c("mark","S","direction"),sign_tallies=c("version","class","background"),
  threshold_effects=c("release","system","mark","method","unit"),
  "fits/MARK/corrections"=c("mark","version","design"),
  "independent/adult_ub_depth_effects"=c("mark","cls"),"independent/all_counts"="run",
  "independent/allmid_tmm"=c("unit","rule"),"independent/n2_tallies"="set",
  "independent/peak_count_rule_check"=c("mark","name"),
  "independent/r_calls_MARK"=c("mark","scale"),"independent/r_calls_MARK_extra"=c("mark","scale"),
  "independent/r_me3"=c("mark","scale"),"independent/r_offsets_MARK"=c("mark","method","unit"),
  library_counts="name",mask_counts=c("system","chrom"),peak_calls_offset_sweep_MARK=c("mark","S"),
  r_factors="name",scale_corrections=c("change","system","mark","method","unit","cls"))
files <- list.files(b,"[.]tsv([.]gz)?$",recursive=TRUE)
old <- list.files(a,"[.]tsv([.]gz)?$",recursive=TRUE)
# Extension fits are handled separately. New workbook positions in the
# site-level lists require an explicit join on harmonized coordinates.
other <- "^extension/|/population[.]tsv|_peak_changes[.]tsv|peak_reclassifications[.]tsv"
files <- files[!grepl(other,files)]
expected <- old[!grepl(other,old)]
if (!setequal(files,expected)) {
  print(list(missing=setdiff(expected,files),extra=setdiff(files,expected)))
  stop("Missing table")
}
same <- unname(tools::md5sum(file.path(a,files)))==unname(tools::md5sum(file.path(b,files)))
receipt <- unchanged_files(a,b,files[same])
write_precise(receipt,file.path(evidence,"23co_normalization_identical.tsv"))
report <- rbindlist(lapply(files[!same],function(f) {
  stem <- sub("[.]tsv([.]gz)?$","",sub("^(exact|corrected)/","",f))
  name <- gsub(paste(marks,collapse="|"),"MARK",stem)
  id <- sub("(_ds1p45M_s[1-3]|_registered|_combined|_rounding|_k36)$","",name)
  if (is.null(ids[[id]])) stop("Uncovered table ",f)
  audit_export(a,b,f,ids[[id]])
}))
write_precise(report,file.path(evidence,"23co_normalization.tsv"))
print(report[changed_missing>0 | changed_sign>0,.(table,field,changed_sign,changed_missing)])
stopifnot(all(report$changed_missing==0L))

# Verify each release's plot inputs and revised uncertainty from the
# actual measurements. An inactive depth offset has no estimated error.
for (directory in c(b,file.path(b,"exact"))) {
  d <- fread(file.path(directory,"adult_offsets_by_date.tsv"))
  x <- fread(file.path(directory,"date_intervals.tsv"))
  for (i in seq_len(nrow(x))) {
    vals <- d[mark==x$mark[i] & method==x$method[i],S]
    stopifnot(length(vals)==x$n[i],abs(mean(vals)-x$mean[i])<1e-12)
    if (sd(vals)==0) stopifnot(is.na(x$lower[i]),is.na(x$upper[i])) else
      stopifnot(max(abs(t.test(vals)$conf.int-c(x$lower[i],x$upper[i])))<1e-12)
  }
  plot <- file.path(directory,"plot")
  points <- fread(file.path(plot,"adult.tsv"))
  positions <- points[d,on=.(method,mark,unit),nomatch=NULL]
  stopifnot(nrow(positions)==nrow(points),all(positions$S==positions$i.S))
  cells <- fread(file.path(plot,"classes.tsv"),colClasses=list(character="label"))
  stopifnot(all(cells$label==sprintf("%+.2f",cells$effect)))
  line <- fread(file.path(plot,"sweep.tsv"))
  age <- fread(file.path(b,"peak_calls_offset_sweep_H2AK119ub.tsv"))
  for (direction_name in c("up","down")) {
    rows <- line[which(line$direction==direction_name)]
    stopifnot(all(rows$n==age[[direction_name]][match(rows$S,age$S)]))
  }
  points <- fread(file.path(plot,"method_calls.tsv"))
  models <- fread(file.path(directory,"peak_calls_H2AK119ub.tsv"))[design=="genotype"]
  for (direction_name in c("up","down")) {
    rows <- points[which(points$direction==direction_name)]
    stopifnot(all(rows$n==models[[direction_name]][match(rows$method,models$method)]))
  }
  cat(directory,nrow(x),"reported collection intervals and all plotted decisions checked.\n")
}
scales <- fread(file.path(difference,"normalization_class_effects.tsv.gz"))
error <- max(abs(scales$change-scales$share_change-scales$offset_change))
stopifnot(error<1e-12)
print(scales[,.(rows=.N,changed_sign=sum(changed_sign),largest=max(abs(change))),by=version])
cat(length(files),"tables,",nrow(receipt),"byte-identical. Largest additive residual",error,"\n")
