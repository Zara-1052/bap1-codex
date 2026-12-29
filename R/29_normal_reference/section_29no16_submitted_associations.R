# 29_normal_reference/section_29no16_submitted_associations.R
# How much of the H3K27me1–RNA association depends on zero RNA or on the gene crosswalk?
# Unit    one submitted 8C row, including the unnamed observation
# Inputs  29no01 8C and 9C source tables, 29no03 physical row keys and 29no04 coding measurements
# Outputs 29_normal_reference/tables/ 63 correlations, 11 strata, individual points and the historical equality diagnostic
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no16_submitted_associations.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
out <- "29_normal_reference/tables"
fields <- c("me1_1","me1_2","rna1","rna2")
sheet <- fread(file.path(out,"parmar_8C.tsv.gz"),dec=".")
paired <- fread(file.path(out,"parmar_remeasured.tsv.gz"),dec=".")
nine <- fread(file.path(out,"parmar_9C.tsv.gz"),dec=".")
confirmed <- fread(file.path(out,"parmar_agreement.tsv"),dec=".")[
                 pop=="overall" & first=="published" & second=="published_rna"]
stopifnot(nrow(sheet)==15419L,!anyNA(sheet[,..fields]),all(as.matrix(sheet[,..fields])>=0),
    nrow(nine)==20994L,sum(nine$late>2*nine$early)==526L,
    nrow(confirmed)==1L,nrow(paired)==11992L,!anyDuplicated(paired$name))

# 29no16.1  Identify the discrepancy that stopped the first check ----
# The named table was written after an extra decimal parse.
# Recreate the shortest source text for both versions before
# reading it with the R reader used for this comparison.
decimal_table <- function(x) {
  frame <- reticulate::r_to_py(as.data.frame(x))
  text <- reticulate::py_to_r(frame$to_csv(sep="\t",index=FALSE,na_rep="NA"))
  as.data.table(read.delim(text=text,check.names=FALSE,stringsAsFactors=FALSE))
}
original <- decimal_table(sheet)
matched <- decimal_table(paired[,c("name",fields),with=FALSE])
i <- match(matched$name,original$name)
stopifnot(!anyNA(i),!anyDuplicated(i),identical(original$name[i],matched$name))
a <- as.matrix(original[i,..fields])
b <- as.matrix(matched[,..fields])
difference <- abs(a-b)
rows <- which(difference>0,arr.ind=TRUE)
issue <- data.table(name=matched$name[rows[,1L]],id=paired$id[rows[,1L]],excel_row=i[rows[,1L]]+1L,
       field=fields[rows[,2L]],worksheet=a[rows],transferred=b[rows],error=difference[rows])
print(issue)
strict <- tryCatch({stopifnot(all(a==b)); "passed"},error=function(e)conditionMessage(e))
cat("Earlier exact equality",strict,"largest absolute difference",max(difference),"\n")
sensitivity <- function(values,reader) {
  histone <- rowMeans(values[,1:2])
  abundance <- rowMeans(values[,3:4])
  data.table(reader,pearson=cor(histone,abundance),spearman=cor(histone,abundance,method="spearman"),
             assigned=sum(abundance>0),changed_ranks=sum(rank(abundance)!=rank(rowMeans(a[,3:4]))))
}
impact <- rbind(sensitivity(a,"original"),sensitivity(b,"transferred"))
print(impact)
write_precise(impact,file.path(out,"worksheet_precision_impact.tsv"))
stopifnot(all(is.finite(difference)),max(difference)<1e-12)
write_precise(issue,file.path(out,"worksheet_precision.tsv"))

# 29no16.2  Compare raw and rank associations inside each RNA range ----
# Use the arithmetic mean for selection even in a correlation
# between two individual columns. Retain all exact zero rows in
# the first analysis and exclude them only when specified.
me1 <- rowMeans(original[,.(me1_1,me1_2)])
rna <- rowMeans(original[,.(rna1,rna2)])
positive_median <- median(rna[rna>0])
groups <- list(all=rep(TRUE,nrow(sheet)),named=original$name %in% matched$name,
       positive=rna>0,above_1=rna>1,above_10=rna>10,
       upper_positive=rna>positive_median,lower_positive=rna>0 & rna<=positive_median)
print(vapply(groups,sum,0))
members <- cbind(excel_row=seq_len(nrow(sheet))+1L,as.data.table(groups))
results <- list()
for (group in names(groups)) {
  keep <- groups[[group]]
  for (histone in c("me1_1","me1_2","mean")) for (transcript in c("rna1","rna2","mean")) {
    x <- if (histone=="mean") me1[keep] else original[[histone]][keep]
    y <- if (transcript=="mean") rna[keep] else original[[transcript]][keep]
    stopifnot(sd(x)>0,sd(y)>0)
    fit <- data.table(group,H3K27me1=histone,RNA=transcript,n=length(x),n_zero=sum(y==0),
            pearson=cor(x,y),spearman=cor(x,y,method="spearman"),log_pearson=cor(log1p(x),log1p(y)))
    if (group=="named" && histone=="mean" && transcript=="mean")
      stopifnot(abs(fit$pearson-confirmed$pearson)<1e-10,abs(fit$spearman-confirmed$rho)<1e-10)
    results[[length(results)+1L]] <- fit
  }
}
survey <- rbindlist(results)
print(survey[H3K27me1=="mean" & RNA=="mean"])
write_precise(members,file.path(out,"figure8_eligibility.tsv.gz"))
write_precise(survey,file.path(out,"parmar_figure8_correlations.tsv"))

# 29no16.3  Give exact zero its own group, then rank positive rows ----
# Ties share an average rank. The x coordinate in the summary
# panel indexes these strata and does not represent linear RNA.
rna_stratum <- function(signal) {
  positive <- signal>0
  bin <- integer(length(signal))
  bin[positive] <- ceiling(10*rank(signal[positive],ties.method="average")/sum(positive))
  stopifnot(all(bin %in% 0:10),all((bin==0)==(signal==0)))
  bin
}
strata <- rna_stratum(rna)
binned <- data.table(group=strata,rna,me1)[,.(n=.N,rna_min=min(rna),rna_median=median(rna),
       rna_max=max(rna),me1_median=median(me1),me1_p25=quantile(me1,.25,names=FALSE),
       me1_p75=quantile(me1,.75,names=FALSE),me1_mean=mean(me1)),by=group][order(group)]
print(binned)
write_precise(binned,file.path(out,"parmar_figure8_bins.tsv"))

# 29no16.4  Reconstruct the plotted measurements from the row-indexed file ----
# Check that the plot keeps every observation. The two extra
# medians use the same RNA groups as the combined measurement.
physical <- fread(file.path(out,"parmar_sheet8_rows.tsv.gz"),dec=".")
points <- as.data.table(reparse_decimal(physical))
stopifnot(nrow(points)==nrow(sheet),all(points$excel_row==seq_len(nrow(sheet))+1L))
points[,mean_me1:=(me1_1+me1_2)/2]
points[,mean_RNA:=(rna1+rna2)/2]
points[,stratum:=rna_stratum(mean_RNA)]
stopifnot(all(points$stratum==strata))
per_sample <- points[,.(n=.N,mean_RNA=median(mean_RNA),mean_me1=median(mean_me1),
       p25=quantile(mean_me1,.25,names=FALSE),p75=quantile(mean_me1,.75,names=FALSE),
       me1_1=median(me1_1),me1_2=median(me1_2)),by=stratum][order(stratum)]
stopifnot(all(per_sample$n==binned$n),max(abs(per_sample$mean_RNA-binned$rna_median))<1e-8,
       max(abs(per_sample$mean_me1-binned$me1_median))<1e-8,max(abs(per_sample$p25-binned$me1_p25))<1e-8,
       max(abs(per_sample$p75-binned$me1_p75))<1e-8)
display <- cbind(binned,per_sample[,.(me1_1,me1_2)])
write_precise(points[,.(excel_row,mean_me1,mean_RNA,stratum)],file.path(out,"parmar_figure8_points.tsv.gz"))
write_precise(display,file.path(out,"parmar_figure8_plot.tsv"))
cat("Saved all",nrow(points),"submitted observations in",out,"\n")
