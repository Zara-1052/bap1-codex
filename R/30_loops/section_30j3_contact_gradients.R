# 30_loops/section_30j3_contact_gradients.R
# Do changes in acetylation and control acetylation level give the same gradient?
# Unit  one arm occurrence among loops with a control H3K27ac overlap
# Inputs  30j2 paired contact and H3K27ac measurements for five editions
# Outputs  tables/ac_{grade_points,deciles,gradient_fits,labels,zoom_changes}.tsv[.gz]
# Working directory  research/R. Rscript 30_loops/section_30j3_contact_gradients.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "30_loops/tables"
measurements <- fread(file.path(out,"ac_grade_input.tsv.gz"),na.strings="NA")
axes <- c(delta_fold="k27ac_fold",bigwig="k27ac_bw",diffbind="k27ac_db",native="native_mean")
editions <- c("mariner","earlier","earlier_wide","later_lab","finest")
cuts <- seq(0,1,by=.1)
lower_upper <- c(.005,.995)

# 30j3.1  Follow the change-versus-change comparison first
# Repeated anchors retain the log2 fold of their own loop. For the change
# and control concentration comparisons, a flag alone is insufficient.
# The workbook must also supply an overlapping peak.
later <- measurements[edition=="later_lab"]
unmatched <- later[is.na(k27ac_fold)]
print(unmatched[1])
panel <- later[is.finite(k27ac_fold)]
print(panel[,.(ends=.N,coordinates=uniqueN(.SD),loops=uniqueN(loop_id)),
            .SDcols=c("chrom","start","end")])
cat("Spearman correlation of the full paired sample",
    cor(panel$k27ac_fold,panel$logFC,method="spearman"),"\n")

# 30j3.2  Keep every observation in the ranks, deciles and straight line
# The original display hides the outer 0.5% of loop log folds on both
# sides. Only the dots are subject to this trimming. Equal values at a
# decile cut go in the lower interval and duplicated cuts are removed.
contact_gradient <- function(data,axis) {
    field <- axes[[axis]]
    selected <- data[is.finite(get(field)) & is.finite(logFC),
                     .(edition,loop_id,cluster,anchor,chrom,start,end,x=get(field),y=logFC)]
    if (axis %in% c("bigwig","native")) {
        selected <- selected[x>0]
        selected[,x := log10(x)]
    }
    selected[,x_axis := axis]
    boundaries <- unique(quantile(selected$x,cuts,type=7L,names=FALSE))
    selected[,decile := cut(x,breaks=boundaries,include.lowest=TRUE,labels=FALSE)]
    limits <- quantile(selected$y,lower_upper,type=7L,names=FALSE)
    selected[,visible := y>=limits[1L] & y<=limits[2L]]
    if (anyNA(selected$decile)) { print(selected[is.na(decile)][1]); stop("No decile assigned") }
    summaries <- selected[,.(n=.N,shown=sum(visible),xm=median(x),ym=median(y),
                            lo=quantile(y,.25,type=7L),hi=quantile(y,.75,type=7L)),
                         by=.(edition,x_axis,decile)][order(decile)]
    summaries[,left := boundaries[decile]]
    summaries[,right := boundaries[decile+1L]]
    line <- lm(y~x,data=selected)
    y_range <- range(selected[visible==TRUE,y])
    plot_padding <- diff(y_range)*.04
    record <- selected[,.(n=.N,shown=sum(visible),rho=cor(x,y,method="spearman"),
        slope=unname(coef(line)[2]),intercept=unname(coef(line)[1]),
        xmin=min(x),xmax=max(x),tail_low=limits[1],tail_high=limits[2],
        ymin=y_range[1]-plot_padding,ymax=y_range[2]+plot_padding),by=.(edition,x_axis)]
    list(points=selected,deciles=summaries,fit=record)
}
change <- contact_gradient(later,"delta_fold")
print(change$deciles)
print(change$fit)
all_panels <- list()
for (version in editions) for (name in names(axes)) {
    all_panels[[paste(version,name)]] <- contact_gradient(measurements[edition==version],name)
}
points <- rbindlist(lapply(all_panels,"[[","points"))
deciles <- rbindlist(lapply(all_panels,"[[","deciles"))
fits <- rbindlist(lapply(all_panels,"[[","fit"))
print(dcast(fits,edition~x_axis,value.var="rho"))
write_precise(points,file.path(out,"ac_grade_points.tsv.gz"))
write_precise(deciles,file.path(out,"ac_deciles.tsv"))
write_precise(fits,file.path(out,"ac_gradient_fits.tsv"))

# 30j3.3  Quantify what the ancillary P label meant
# The QC helper uses a Student t reference for Spearman rho, but when
# that upper tail underflows it substitutes a normal-tail approximation.
# Keep the t calculation in log space to avoid that substitution. Neither
# label measures independent biological replication. Many arms, loops
# and tissue samples are shared. See 30j for chromosome omission.
labels <- copy(fits[,.(edition,x_axis,n,rho)])
labels[,degrees := n-2L]
labels[,t_stat := abs(rho)*sqrt(degrees/(1-rho^2))]
labels[,log10_t := (log(2)+pt(t_stat,degrees,lower.tail=FALSE,log.p=TRUE))/log(10)]
labels[,underflow := pt(t_stat,degrees,lower.tail=FALSE)==0]
labels[,log10_old := log10_t]
labels[underflow==TRUE,log10_old := (log(2)-t_stat^2/2-log(t_stat)-log(2*pi)/2)/log(10)]
to_print <- function(x) sprintf("%.1fe%d",10^(x-floor(x)),as.integer(floor(x)))
labels[,reported := to_print(log10_old)]
labels[,t_tail := to_print(log10_t)]
labels[,log10_shift := log10_t-log10_old]
print(labels[x_axis=="delta_fold",.(edition,n,rho,reported,t_tail,log10_shift)])
write_precise(labels,file.path(out,"ac_labels.tsv"))

# 30j3.4  A different baseline can put an arm in a different decile
# Compare the default summary and full mean on identical arm occurrences.
# The main panel instead uses mutant-minus-control DiffBind estimates.
keys <- c("edition","loop_id","cluster","anchor","chrom","start","end")
original <- points[x_axis=="bigwig"]
direct <- points[x_axis=="native"]
stopifnot(!anyDuplicated(original,by=keys),!anyDuplicated(direct,by=keys))
paired <- merge(original,direct,by=keys,all=TRUE,suffixes=c("_old","_native"))
if (anyNA(paired)) { print(paired[!complete.cases(paired)][1]); stop("Unequal baseline populations") }
delta <- paired[,.(n=.N,summary_changed=sum(x_old!=x_native),decile_changed=sum(decile_old!=decile_native),
                   max_log10_gap=max(abs(x_old-x_native))),by=.(edition,width=end-start)]
print(delta[edition=="later_lab"])
write_precise(delta,file.path(out,"ac_zoom_changes.tsv"))
cat("Saved full ranks, assignment cutoffs and plotting records in",out,"\n")
