# verification/chromatin/check_23co13_15.R
# Run from research/R with Rscript verification/chromatin/check_23co13_15.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"
a <- "28_specificity/tables"
b <- file.path(corrections,"28_specificity")
releases <- c("float32","width_only","global","local","fixed","corrected")

# Compare all measured TSV exports by stable observation and record
# unmatched rows separately. Require byte identity of every unaffected
# table and every rendered PNG. Rebuild the key for the one-base shift.
base <- c("universe","subset","tmin","cre","ref")
tail <- c(base,"rank","tail","direction")
tail_split <- c(tail,"sel","held")
selection <- c(tail_split,"null","weighting","draw")
band <- c(base,"band","direction")
covariance <- c(base,"null","weighting")
sized <- c("tmin","ref","rank","direction","null")
ids <- list(
 "changes/band_assignments"=c("id","band","draw","test","set"),
 "changes/bands"=band,
 "changes/changed_peak_calls"=c("id","band","draw","test","peak","transition"),
 "changes/covariance"=covariance,"changes/eligible"=c("id","null","draw"),
 "changes/pairs"=tail_split,"changes/selection"=selection,
 "changes/split_bands"=c(base,"draw","band","sel","held","direction"),
 "changes/tail_assignments"=c("id","null","draw","weighting","rank","sel","held","tail","direction"),
 "changes/tails"=tail,
 "changes/thresholds"=c(base,"draw","band","sel","held","decile"),
 "changes/estimate_changes"=c("contrast","table","field"),
 "changes/diffbind"=sized,"changes/diffbind_observed"=c("ref","set","date"),
 "changes/population"=c("universe","ref","null"),
 "effects/band_calls"=c(base,"band","draw","sel","held","direction"),
 "effects/band_thresholds"=c(base,"band","draw","sel","held","decile"),
 "effects/crosspair_cov"=c(covariance,"draw","pairA","pairB"),
 "effects/density_strata"=c("universe","subset","tmin","ref","set","decile","sel"),
 "effects/diffbind_cutoffs"=c(sized,"sel","held"),
 "effects/diffbind_heldout_sized"=c(sized,"sel","held"),
 "effects/diffbind_insample_excess"=c("ref","set","date"),
 "effects/filters"=base,"effects/heldout_tails"=selection,
 "effects/null_eligibility"=c(base,"null"),"effects/selection_trace"=selection,
 "null/window_sizes"=c("universe","space","kind"),
 "peaks_ub"=c("chrom","source_start","end","set"),
 "placement/support"=c("space","universe","kind","draw","seed"),
 "placement/ub_q0"=c("space","universe","kind","peak","draw","seed"),
 "placement/ub_q01"=c("space","universe","kind","peak","draw","seed"),
 "probe/quiet_windows"=c("peak","draw","chrom","start","end"),
 "probe/rank_correlations"="measure",
 "summary/band_summary"=band,"summary/crosspair_summary"=covariance,
 "summary/density_summary"=c("universe","subset","ref","set","decile"),
 "summary/diffbind_heldout_summary"=sized,
 "summary/diffbind_insample_summary"=c("ref","set"),
 "summary/per_split"=tail_split,"summary/tails_summary"=tail,
 "diffbind_composition"=c("set","cls"),
 "width_consequences"=c("chrom","source_start","end","set"))
files <- list.files(b,"[.]tsv([.]gz)?$",recursive=TRUE)
earlier <- list.files(a,"[.]tsv([.]gz)?$",recursive=TRUE)
stopifnot(setequal(files,earlier))
identical_bytes <- unname(tools::md5sum(file.path(a,files)))==unname(tools::md5sum(file.path(b,files)))
unchanged <- unchanged_files(a,b,files[identical_bytes])
write_precise(unchanged,file.path(evidence,"23co_specificity_identical.tsv"))
fields <- unmatched <- list()
for (file in files[!identical_bytes]) {
  stem <- sub("[.]tsv([.]gz)?$","",file)
  key <- sub("^(fixed|corrected|local|width_only|global|float32)/","",stem)
  key <- sub("^changes/(mask_fixed|mask_redrawn|cre_filter|width)/","changes/",key)
  if (is.null(ids[[key]])) stop("Field mapping absent for ",file)
  left <- fread(file.path(a,file))
  right <- fread(file.path(b,file))
  if ("source_start" %in% ids[[key]]) {
    left[,source_start:=start]
    right[,source_start:=ifelse(set=="me3",start,start+1L)]
  }
  id <- intersect(ids[[key]],names(left))
  stopifnot(!anyDuplicated(left,by=id),!anyDuplicated(right,by=id))
  previous <- left[!right,on=id]
  current <- right[!left,on=id]
  unmatched[[file]] <- data.table(file,old=nrow(left),new=nrow(right),lost=nrow(previous),added=nrow(current))
  if (nrow(previous)+nrow(current)>0L) {
    cat(file,nrow(previous),"removed and",nrow(current),"new rows.\n")
    positions <- rbindlist(list(previous=previous,revised=current),idcol="source")
    target <- gsub("/","_",file)
    write_precise(positions,file.path(evidence,paste0("23co_unpaired_",target)))
    left <- left[!previous,on=id]
    right <- right[!current,on=id]
  }
  if (length(setdiff(names(left),id))) fields[[file]] <- audit_fields(left,right,id,file)
}
numbers <- rbindlist(fields)
positions <- rbindlist(unmatched)
write_precise(numbers,file.path(evidence,"23co_specificity.tsv"))
write_precise(positions,file.path(evidence,"23co_specificity_keys.tsv"))
print(positions[lost>0 | added>0])
cat(nrow(numbers),"paired fields,",sum(numbers$changed_missing),"missingness changes.\n")
cat(nrow(unchanged),"of",length(files),"TSV files byte-identical, including all plot coordinates.\n")
fig <- "23_peak_coordinates/figures/28_specificity"
comparison <- unchanged_files("28_specificity/figures",fig,list.files(fig,"[.]png$",recursive=TRUE))
print(comparison)
write_precise(comparison,file.path(evidence,"23co_specificity_plots.tsv"))
cat("Checked",nrow(comparison),"renderings and all exported measurement tables.\n")
