# 29_specificity/section_29sp18_assay_figure_data.R
# Which laboratory and public measurements put the K36 contrast on a common scale?
# Unit    a track ratio, quiet-window decile or two-split sensitivity estimate
# Inputs  29sp10 group ratios, 29sp13 independent gradients and 29sp14 re-estimated changes
# Outputs 29_specificity/tables/ plotted cohorts, tracks, gradients, endpoints and assumption grid
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp18_assay_figure_data.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_specificity/tables"
means <- fread(file.path(out,"laas_all_ratios.tsv.gz"))
tracks <- fread(file.path(out,"laas_all_libraries.tsv.gz"))
gradient <- fread(file.path(out,"specificity_P21_gradients.tsv.gz"))
model <- fread(file.path(out,"specificity_rank.tsv"))
cohort_order <- c("ctrl","mut","P21","P7")

# 29sp18.1  Display each contributing track beside its group estimate ----
# The bars reflect chromosome resampling. The public references
# contribute one track each and cannot supply an animal interval.
selected <- means[mark=="H3K36me3" & group=="both_upper_quartile" & assay!="input"]
selected[,x:=match(cohort,cohort_order)-1L]
selected[,label:=sprintf("%.2f",ratio)]
points <- tracks[mark=="H3K36me3" & group=="both_upper_quartile" & assay!="input"]
setorder(points,cohort,index)
points[,x:=match(cohort,cohort_order)-1L+if (.N==1L) 0 else seq(-.155,.155,length.out=.N),by=cohort]
checked <- points[,.(mean=mean(ratio)),by=cohort]
stopifnot(all(selected$n==200L & selected$n_ref==124L),
     all(abs(selected$ratio-checked$mean[match(selected$cohort,checked$cohort)])<1e-12))
curve <- gradient[strict=="full" & mark=="H3K36me3"]
stopifnot(all(curve[,sum(n),by=cohort]$V1==1477L))
write_precise(selected,file.path(out,"plotted_means.tsv"))
write_precise(points,file.path(out,"plotted_libraries.tsv"))
write_precise(curve,file.path(out,"plotted_gradients.tsv"))

# 29sp18.2  Keep the two physical split estimates with their mean ----
# Exclude the observed-gradient scenario from the percentage
# grid. The two-split range is a sensitivity band.
percent <- model[endsWith(mode,"pct")]
percent[,percent:=as.integer(sub("pct$","",mode))]
arms <- melt(percent,id.vars=c("mark","percent","half"),measure.vars=c("held_27","held_rna"),
            variable.name="endpoint",variable.factor=FALSE)
curves <- dcast(arms,mark+endpoint+percent~half,value.var="value")
curves[,mean:=(get("0")+get("1"))/2]
stopifnot(nrow(curves)==44L,all(curves[,.N,by=.(endpoint,mark)]$N==11L))
print(curves[percent==30])
write_precise(curves,file.path(out,"specificity_plot_curves.tsv"))
cat("Saved the two profile comparisons and all",nrow(curves),"two-split estimates in",out,"\n")
