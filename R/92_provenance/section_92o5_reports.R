# 92_provenance/section_92o5_reports.R
# Could the BED-origin correction change an interval, plotted comparison or quoted claim?
# Unit  observed site group, model term, displayed point or report row
# Inputs  the two runs of 22k–r and 25f–u described in the 92 guide
# Outputs  92_provenance/tables/overlay/consequences/ including point, interval,
#          support, calibration and step-specific change tables
# Working directory  research/R. Rscript 92_provenance/section_92o5_reports.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
current <- "92_provenance/tables/overlay"
out <- file.path(current,"consequences")
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 92o5.1  Compare the points plotted for each matched date or pair ----------
# Only a value with the same key in both analyses is compared. Require
# the expected one-to-one match even when a plotted response is missing.
paired_values <- function(file,keys,field) {
    source <- if (startsWith(file,"assays/")) "25_assays/tables" else "22_ubiquitin/tables"
    a <- fread(file.path(source,sub("^assays/","",file)))
    b <- fread(file.path(current,file))
    if (anyDuplicated(a,by=keys) || anyDuplicated(b,by=keys)) {
        print(a[duplicated(a,by=keys)][1])
        stop("Ambiguous measurements in ",file)
    }
    old <- a[,c(keys,field),with=FALSE]
    revised <- b[,c(keys,field),with=FALSE]
    joined <- merge(old,revised,by=keys,all=FALSE,suffixes=c("_old","_new"))
    stopifnot(nrow(joined)==nrow(old),nrow(joined)==nrow(revised))
    joined
}
compare_effects <- function(file,keys,field) {
    x <- paired_values(file,keys,field)
    setnames(x,paste0(field,c("_old","_new")),c("reported","corrected"))
    x[,`:=`(difference=corrected-reported,missing_changed=xor(is.na(reported),is.na(corrected)),
           reversed=sign(corrected)!=sign(reported))]
    x
}
curve <- compare_effects("main_figure/distance_points.tsv",c("date","gene_set","exclusion","distance"),"log2_mut_ctrl")
sensitivity <- compare_effects("sensitivity/plot_distance.tsv",c("date","gene_set","exclusion","distance"),"log2_mut_ctrl")
restricted <- compare_effects("sensitivity/audit/restricted_dates.tsv",
                               c("cls","restriction","distance","date"),"log2_mut_ctrl")
class_plot <- compare_effects("assays/plots/class_points.tsv",
            c("version","assay","unit","quantity","status","shown","conditional"),"value")
polycomb <- compare_effects("assays/plots/polycomb_points.tsv",
            c("version","assay","unit","group","included"),"value")
print(curve[order(-abs(difference))][1:3])
print(class_plot[version=="readable" & shown==TRUE][order(-abs(difference))][1:3])

# 92o5.2  Check confidence limits as well as their central estimate ---------
# Estimates and limits are log2 contrasts. Record changes in whether
# each interval includes zero without treating a tiny change as a crossing.
intervals <- function(file,keys,field) {
    x <- paired_values(file,keys,c(field,"lo","hi","df"))
    setnames(x,paste0(field,c("_old","_new")),c("estimate_old","estimate_new"))
    x[,`:=`(reported=estimate_old,corrected=estimate_new,difference=estimate_new-estimate_old,
           missing_changed=xor(is.na(estimate_new),is.na(estimate_old)),
           reversed=sign(estimate_old)!=sign(estimate_new),
           lower_shift=lo_new-lo_old,upper_shift=hi_new-hi_old,
           covers_before=lo_old<=0 & hi_old>=0,covers_after=lo_new<=0 & hi_new>=0)]
    x[,crossing:=covers_before!=covers_after]
    stopifnot(identical(x$df_old,x$df_new))
    x
}
unit_intervals <- intervals("assays/uncertainty/intervals.tsv",c("model","source","subset","quantity"),"est")
library_intervals <- intervals("assays/uncertainty/library_level_all.tsv",c("assay","subset","quantity"),"estimate")
domain_intervals <- intervals("assays/uncertainty/library_level_contrast.tsv",c("subset","contrast"),"estimate")
print(library_intervals[crossing==TRUE | reversed==TRUE])

# 92o5.3  Could an alternative pairing or a direction check move a claim? --
# Keep each permutation, class, assay and cohort. Include the raw and
# enrichment-adjusted pairing summaries, and the corrected lab-only
# measurement for the two-million-spot diagnostic.
key <- c("assay","cohort","pairing","quantity","original_pairing")
raw <- compare_effects("assays/reassignment/pairing_sensitivity.tsv",key,"raw_mean")
adjusted <- compare_effects("assays/reassignment/pairing_sensitivity.tsv",key,"adj_mean")
directions <- compare_effects("assays/direction/paired_changes.tsv",c("assay","pair","class"),"half_minus_full")
spot <- compare_effects("assays/routes/route_parity_effects.tsv","class","lab_trimmomatic_bt2.4.2")
print(spot[class %in% c("ov_up","ov_down")])
# For the absent public alignment the revised lab-to-public difference
# is undefined. The older published aggregate cannot locate individual reads.
quotes <- paired_values("assays/revisions/quoted_values.tsv",c("row","measurement"),
                      c("old","new","changed","ring1b_260810_pairs_only_new"))
quotes[,differs:=old_old!=old_new | new_old!=new_new | changed_old!=changed_new |
         !(fifelse(is.na(ring1b_260810_pairs_only_new_old),"",ring1b_260810_pairs_only_new_old)==
           fifelse(is.na(ring1b_260810_pairs_only_new_new),"",ring1b_260810_pairs_only_new_new))]
print(quotes[differs==TRUE])
write_precise(quotes,file.path(out,"report_rows.tsv"))

# 92o5.4  Preserve every input to these maxima and direction counts --------
tables <- list(main_distance=curve,distance=sensitivity,restriction=restricted,
              class_figure=class_plot,polycomb_figure=polycomb,unit_intervals=unit_intervals,
              library_intervals=library_intervals,domain_intervals=domain_intervals,
              raw_pairings=raw,adjusted_pairings=adjusted,half_minus_full=directions,
              spot_lab_only=spot)
overview <- rbindlist(lapply(names(tables),function(label) {
    x <- tables[[label]]
    write_precise(x,file.path(out,paste0(label,".tsv")))
    n_cross <- if ("crossing" %in% names(x)) sum(x$crossing,na.rm=TRUE) else NA_integer_
    data.table(display=label,n=nrow(x),numeric_changes=sum(x$difference!=0,na.rm=TRUE),
       largest=max(abs(x$difference),na.rm=TRUE),sign_changes=sum(x$reversed,na.rm=TRUE),
       interval_changes=n_cross,missing_changes=sum(x$missing_changed))
}))
print(overview)
write_precise(overview,file.path(out,"reports_summary.tsv"))
cat("Saved comparison inputs under",out,"\n")
