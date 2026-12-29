# 92_provenance/section_92f2_change_bounds.R
# How large is the first-mate correction outside the main selected category?
# Unit  split, category and date or a matched compartment comparison
# Inputs  25v temporal variants, 92b2 date effects and 92e2 matched strata
# Outputs  92_provenance/tables/checks/{split_changes,group_changes,
#          largest_changes,matched_changes,date_changes}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92f2_change_bounds.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "92_provenance/tables/checks"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
splits <- fread("25_assays/tables/revisions/temporal_variants.tsv")
dates <- fread("92_provenance/tables/time/by_date.tsv")
matched <- fread("92_provenance/tables/compartment/comparison_pairs.tsv")

# 92f2.1  Preserve the original broader set from the inline calculation -----
# The later saved script narrowed the list to eight response columns.
# Compare the same selecting dates and groups under both count versions.
ids <- c("version","ub_sel","ac_sel","group")
final <- c("p12_ub","p12_ac","ctrl_dev_ub","ctrl_dev_ac","ctrl_dev_ub_heldout_ctrls",
           "ctrl_dev_ac_heldout_ctrls","p12_ub_ros","p12_ac_ros")
early <- c(final,"ctrl_dev_ub_selection_ctrls","ctrl_dev_ac_selection_ctrls",
           "p12_ub_pc0.1","p12_ac_pc0.1","p12_ub_pc2","p12_ac_pc2")
z <- melt(splits,id.vars=ids,measure.vars=early,variable.name="quantity",variable.factor=FALSE)
d <- dcast(z,ub_sel+ac_sel+group+quantity~version,value.var="value")
d[,change:=full-historical]
means <- d[,.(earlier=mean(historical),current=mean(full),difference=mean(change)),by=.(group,quantity)]
largest <- d[,.(max_abs=max(abs(change))),by=quantity]
largest[,saved:=quantity %in% final]
print(largest)
print(means[quantity %in% final][order(-abs(difference))][1:3])
write_precise(d,file.path(out,"split_changes.tsv"))
write_precise(means,file.path(out,"group_changes.tsv"))
write_precise(largest,file.path(out,"largest_changes.tsv"))

# 92f2.2  Which individual dates or matched subsets change sign? ------------
date_change <- dcast(dates[age=="P12" & version %in% c("half","fixed")],
                     mark+age+date+group~version,value.var="effect")
date_change[,`:=`(difference=fixed-half,reversed=(fixed>0)!=(half>0))]
print(date_change[reversed==TRUE])
matched[,changed:=age=="P12" | mark=="ring1b"]
summary <- matched[,.(cells=.N,maximum=max(abs(delta_mean)),n_sign_count=sum(n_neg_orig!=n_neg_fixed)),by=changed]
print(summary)
write_precise(date_change,file.path(out,"date_changes.tsv"))
write_precise(summary,file.path(out,"matched_changes.tsv"))
cat("Saved change bounds across all groups and dates in",out,"\n")
