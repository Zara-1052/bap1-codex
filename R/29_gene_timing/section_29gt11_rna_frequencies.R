# 29_gene_timing/section_29gt11_rna_frequencies.R
# How common is a negative RNA response in one independently illustrated H3K36me2 split?
# Unit    one of 760 expressed genes, with a chosen and held-out K36 response and three fitted RNA coefficients
# Inputs  29gt06 measured genes, 29l0 library measurements and 29j event interval method
# Outputs 29_gene_timing/tables/ gene_illustration data, frequencies, risk ratios and earlier tested denominator
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt11_rna_frequencies.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_positions.R")
out <- gene_root
d <- profile_genes()$sites
panel <- k36_panels(d,six=TRUE)$k36me2
selected <- c(2L,5L)
held <- c(1L,4L)

# 29gt11.1  Identify the upper and lower quarters without matching ----
# Use one male and one female pair to select, and two other pairs
# for validation. This illustration uses one assignment only and
# does not provide a replication test for the fitted RNA model.
change <- panel[,2L,]-panel[,1L,]
score <- rowMeans(change[,selected])
check <- rowMeans(change[,held])
cuts <- as.numeric(quantile(score,c(.25,.75),type=7))
x <- d[,.(landmark,chrom,center,id10,name,early_start)]
x[,c("selected","held"):=list(score,check)]
x[,quarter:=ifelse(selected<=cuts[1L],"lower",ifelse(selected>=cuts[2L],"upper","middle"))]
x[,c("local_K27","local_ub","local_ac"):=list(d$me3_d,d$ub_d,d$ac_d)]
print(x[,.(n=.N,selected=mean(selected),held=mean(held)),by=quarter])

# 29gt11.2  Count changes and FDR calls using the available adjusted P values ----
# The first code counted nonmissing Boolean decisions as tests.
# A missing adjusted P value becomes a false decision there. Show
# the original count separately from the count of reported values.
summaries <- calls <- list()
for (age in rna_terms) {
  field <- paste0("log2_",age)
  adjusted <- paste0("padj_",age)
  x[,(c(field,adjusted)):=list(d[[field]],d[[adjusted]])]
  v <- x[[field]]
  q <- x[[adjusted]]
  hit <- !is.na(q) & q<.05
  for (group in sort(unique(x$quarter))) {
    i <- which(x$quarter==group)
    y <- v[i]
    value <- data.table(stage=age,quarter=group,n=length(i),
          n_tested=sum(!is.na(q[i])),n_fdr_available=sum(!is.na(q[i])),
          negative=sum(y<0),positive=sum(y>0),below_half=sum(y < -.5),above_half=sum(y>.5),
          negative_call=sum(hit[i] & y<0),positive_call=sum(hit[i] & y>0),n_zero=sum(y==0),
          mean=mean(y),median=median(y),q10=as.numeric(quantile(y,.1)),q90=as.numeric(quantile(y,.9)),
          chosen=mean(x$selected[i]),held=mean(x$held[i]),first_denominator=sum(!is.na(hit[i])))
    summaries[[length(summaries)+1L]] <- value
  }

  # 29gt11.3  Contrast upper and lower event rates on 10,000 chromosome draws ----
  # Suppress a ratio interval if either observed arm has no events.
  use <- x$quarter!="middle"
  flags <- list(negative=v<0,below_half=v < -.5,negative_call=v<0 & hit,positive=v>0,
                 above_half=v>.5,positive_call=v>0 & hit)
  for (label in names(flags)) {
    event <- as.data.table(event_comparison(x$chrom[use],x$quarter[use]=="upper",flags[[label]][use],label,age))
    if (event$events_case==0L || event$events_other==0L)
      event[,c("rr_lo","rr_hi"):=list(NA_real_,NA_real_)]
    calls[[length(calls)+1L]] <- event
  }
}
counts <- rbindlist(summaries)
previous <- copy(counts)
previous[,n_tested:=first_denominator]
print(counts[,.(stage,quarter,n,first_denominator,n_tested,negative,negative_call)])
write_precise(x,file.path(out,"gene_illustration.tsv.gz"))
write_precise(counts[,!"first_denominator"],file.path(out,"gene_illustration_counts.tsv"))
write_precise(previous[,!"first_denominator"],file.path(out,"gene_illustration_counts_initial.tsv"))
write_precise(rbindlist(calls),file.path(out,"gene_illustration_rates.tsv"))
cat("Saved all",nrow(x),"gene records and",length(calls),"frequency comparisons in",out,"\n")
