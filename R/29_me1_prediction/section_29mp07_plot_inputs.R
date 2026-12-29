# 29_me1_prediction/section_29mp07_plot_inputs.R
# Does a single methylation mark predict responses more strongly between long genes than within them?
# Unit    one gene, one rank-defined group or one held prediction estimate
# Inputs  29c14 profiles, 29c21 associations, 29mp04 summary and 29mp05 thresholds
# Outputs 29_me1_prediction/tables/ plotted measurements and deciles, quartile calls, prediction intervals and annotation values
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp07_plot_inputs.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/assay_inputs.R")
out <- prediction_root
d <- fread(file.path(study_tables,"coding_methyl_forms.tsv.gz"),dec=".")
associations <- fread(file.path(study_tables,"coding_methyl_associations.tsv"),dec=".")
tests <- fread(file.path(out,"me1_prediction_initial_summary.tsv"),dec=".")
main <- "coding_map30_depth_main"

# 29mp07.1  Use edgeR effects on the two scatter plots ----
# One measured response requires estimates for both marks.
# The long-gene panel is a selected subset of these points.
genes <- d[is.finite(me1) & is.finite(adult)]
omitted <- d[!is.finite(me1) | !is.finite(adult),.(id,name,me1,adult)]
long <- genes[expressed & gene_bp>=100000L]
sets <- list(all=genes,long_expressed=long)
write_precise(omitted,file.path(out,"scatter_exclusions.tsv"))
points <- deciles <- notes <- list()
for (label in names(sets)) {
  data <- sets[[label]][,.(id,name,chrom,gene_bp,me1,adult,q_adult)]
  expected <- associations[model==main & group==label & predictor=="me1" & outcome=="adult"]
  r <- cor(data$me1,data$adult)
  stopifnot(nrow(expected)==1L,nrow(data)==expected$n,abs(r-expected$pearson)<1e-10)
  cutoffs <- quantile(data$me1,seq(0,1,.1),names=FALSE)
  data[,decile:=cut(me1,cutoffs,include.lowest=TRUE,right=TRUE,labels=FALSE)-1L]
  data[,group:=label]
  points[[label]] <- data
  deciles[[label]] <- data[,.(n=.N,x=mean(me1),y=mean(adult),group=label),by=decile][order(decile)]
  notes[[label]] <- data.table(group=label,n=nrow(data),pearson=r,Q2=expected$R2cv)
}
print(rbindlist(notes))
write_precise(rbindlist(notes),file.path(out,"scatter_statistics.tsv"))
write_precise(rbindlist(points),file.path(out,"scatter_points.tsv.gz"))
write_precise(rbindlist(deciles),file.path(out,"methyl_plot_deciles.tsv"))

# 29mp07.2  Assign both quartile cut points inclusively at the extremes ----
# At the median itself the gene stays in the second quarter.
# Keep every other long gene in the no-call count.
q <- quantile(long$me1,c(.25,.5,.75),names=FALSE)
long[,quartile:=findInterval(me1,q,left.open=TRUE)]
long[me1>=q[3],quartile:=3L]
long[,gain:=adult>0 & q_adult<.05]
long[,loss:=adult<0 & q_adult<.05]
rates <- long[,.(total=.N,gain=sum(gain),loss=sum(loss),first=min(me1),last=max(me1),
                mean=mean(adult)),by=quartile][order(quartile)]
rates[,other:=total-gain-loss]
print(rates)
stopifnot(sum(rates$total)==nrow(long),all(rates$other>=0))
write_precise(rates,file.path(out,"methyl_plot_quarters.tsv"))
write_precise(long[,.(id,quartile,gain,loss)],file.path(out,"plotted_quarters.tsv.gz"))

# 29mp07.3  Compare held predictions on the mean log-count scale ----
# These use the same fitted model family as the scatter
# annotations but a different definition of response.
labels <- c("measured","short","long","within_inner")
scores <- tests[version=="pooled" & outcome=="adult" & model=="me1"][match(labels,scope)]
stopifnot(identical(scores$scope,labels),all(scores$genes==c(17332L,5999L,1471L,1451L)))
print(scores[,.(scope,n,genes,Q2,chr_lo,chr_hi)])
write_precise(scores,file.path(out,"methyl_plot_prediction.tsv"))
cat("Saved the gene-level and block-level plotting tables in",out,"\n")
