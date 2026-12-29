# verification/chromatin/check_23co04.R
# Run from research/R with Rscript verification/chromatin/check_23co04.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# Exact identity required for all unaffected signals, mask assignments,
# sampled coordinates and regional fits. A redistribution among overlays
# must conserve the sum within each original control class and height.
a <- "24_scale/tables"
b <- file.path(corrections,"24_scale")
ids <- list(overlap_totals="set",class_sums=c("type","lib"),date_effects=c("date","scale"),
            date_effects_dec_sensitivity=c("date","scale"),threshold_location=c("selection","type","lib"),
            threshold_fractions=c("selection","type","lib"))
names_changed <- file.path("trace",paste0(names(ids),".tsv"))
all_files <- list.files(b,"[.]tsv([.]gz)?$",recursive=TRUE)
unchanged <- unchanged_files(a,b,setdiff(all_files,names_changed))
write_precise(unchanged,file.path(evidence,"23co_scale_identical.tsv"))
fields <- rbindlist(lapply(seq_along(ids),function(i)
  audit_export(a,b,names_changed[i],ids[[i]])))
print(fields[changed>0,.(table,field,changed,max_abs,changed_sign)])
write_precise(fields,file.path(evidence,"23co_scale.tsv"))
for (name in c("trace/quiet_candidates","trace/regions","trace/eligibility","trace/region_sums",
               "density/tail_assignments","density/density_assignments","heldout/decile_assignments",
               "selection/selection_model","selection/peak_library_hits")) {
  p <- paste0(name,".rds")
  x <- readRDS(file.path(a,p))
  y <- readRDS(file.path(b,p))
  if (!identical(x,y)) stop("Difference in ",p)
  cat(p,"all fields identical.\n")
}

# Marginalize the joint histograms before comparing the underlying data.
# Input BigWig values are single precision. Exact sums of integer bin
# counts are possible even for ladders affected by decimal rounding.
for (chr in c(paste0("chr",1:19),"chrX")) {
  path <- file.path("trace/chromosomes",paste0(chr,".rds"))
  u <- readRDS(file.path(a,path))
  v <- readRDS(file.path(b,path))
  keep <- setdiff(names(u),c("frequency","totals"))
  for (k in keep) if (!identical(u[[k]],v[[k]])) stop(chr," ",k," differs")
  marginal <- function(x) x[,.(n=sum(bins)),by=.(type,lib,lab,height)][order(type,lib,lab,height)]
  old <- marginal(u$frequency)
  new <- marginal(v$frequency)
  if (!identical(old,new)) stop("Changed heights in ",chr)
  stopifnot(identical(u$totals[field<10],v$totals[field<10]))
  cat(chr,nrow(old),"marginals, region totals and primary classes identical.\n")
}
effect <- fread(file.path(difference,"scale_effects.tsv"))
stopifnot(all(effect[!grepl("^ub_",measure),change==0 | is.na(change)]))
print(effect[!is.na(change),.(max_abs=max(abs(change)),sign_changes=sum(changed_sign)),by=measure])
cat(nrow(unchanged),"unchanged files. All revised coordinates and selection panels accounted for.\n")
