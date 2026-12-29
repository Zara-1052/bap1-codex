# 72_tet_changes/section_72e_gene_responses.R
# Do the same genes change after adult Tet deletion and Bap1 loss?
# Unit: a complete gene profile or valley, conditional on the 72d selection.
# Inputs: 72d primary and split measurements and 72a chromosome multiplicities.
# Outputs: 72_tet_changes/tables/{gene_groups,gene_correlations,
# gene_memberships,long_both_points}.tsv.gz and historical/empty_resamples.tsv
# Working directory: research/R
# Rscript 72_tet_changes/section_72e_gene_responses.R

suppressPackageStartupMessages(library(dplyr))
source("72_tet_changes/gene_groups.R")
source("shared/precision.R")
history <- "72_tet_changes/historical"
dir.create(history,recursive=TRUE,showWarnings=FALSE)
genes <- gene_panel()
panels <- selected_genes()
values <- gene_states()
draws <- pc_draws()
minimum_loci <- 10L
minimum_chromosomes <- 10L
zero_pp <- 1e-6
data.table::setDTthreads(1L)

# 1. Follow jointly expressed long genes first. Keep a single
# complete population across all comparisons, including H share.
# Report how many change in the same direction as well as the
# association of their ranks. Effects are in percentage points.
main <- panels$primary$long_both & complete.cases(values$primary)
points <- data.frame(genes[main,c("id","name","chrom","start","end","n","gc56","pc56")],
                     values$primary[main, ])
print(head(points[c("name","n","pcKO_h","baKO_h","pcKO_r","baKO_r")]))
print(with(points,table(Tet=sign(pcKO_h),Bap1=sign(baKO_h))))
print(with(points,cor(pcKO_h,baKO_h,method="spearman")))
write_precise(points,file.path(tet_tables,"long_both_points.tsv.gz"))

# 2. The initial chromosome procedure could draw no Hox genes.
# Record every affected draw. The revised summaries suppress mean
# intervals for groups on fewer than ten chromosomes and correlation
# intervals for these groups or for forty or fewer loci.
empty <- members <- list()
for (panel in names(panels)) {
  complete <- complete.cases(values[[panel]])
  for (label in names(panels[[panel]])) {
    selected <- which(panels[[panel]][[label]])
    key <- paste(panel,label)
    if (length(selected)) members[[key]] <- data.frame(panel,group=label,
          id=genes$id[selected],complete=complete[selected])
    i <- selected[complete[selected]]
    if (length(i)<minimum_loci) next
    n <- tabulate(match(genes$chrom[i],chromosomes),nbins=19L)
    lost <- which(draws %*% n==0)
    if (length(lost)) empty[[key]] <- data.frame(panel,group=label,loci=length(i),
              chromosomes=sum(n>0),draw=lost)
  }
}
failures <- bind_rows(empty)
print(count(failures,panel,group))
write_precise(failures,file.path(history,"empty_resamples.tsv"))
write_precise(bind_rows(members),file.path(tet_tables,"gene_memberships.tsv.gz"))

# 3. Rank only once on the selected set, averaging ties. A draw
# changes the chromosome weights of these ranks. Reranking copies
# of the same gene would estimate a different uncertainty.
rank_limits <- function(x,y,chr) {
  a <- rank(x,ties.method="average")
  b <- rank(y,ties.method="average")
  z <- chromosome_means(cbind(a,b,a*a,b*b,a*b),chr,draws)
  v1 <- z[,3]-z[,1]^2
  v2 <- z[,4]-z[,2]^2
  sampled <- (z[,5]-z[,1]*z[,2])/sqrt(v1*v2)
  quantile(sampled,c(.025,.975),names=FALSE)
}
print(with(points,rank_limits(pcKO_h,baKO_h,chrom)))

# 4. Compare adult perturbations, normal development and adult
# baseline separately. The four quadrant counts omit a narrow band
# on either axis, while the correlations include all observed pairs.
compare_pair <- function(data,chrom,mark,first,second,intervals) {
  a <- data[[paste(first,mark,sep="_")]]
  b <- data[[paste(second,mark,sep="_")]]
  if (n_distinct(a)<2L || n_distinct(b)<2L) return(NULL)
  ci <- if (intervals && length(a)>40L) rank_limits(a,b,chrom) else c(NA_real_,NA_real_)
  data.frame(met=mark,x=first,y=second,rho=cor(a,b,method="spearman"),lo=ci[1],hi=ci[2],
       both_positive=sum(a>zero_pp & b>zero_pp),both_negative=sum(a< -zero_pp & b< -zero_pp),
       only_pc_positive=sum(a>zero_pp & b< -zero_pp),only_ba_positive=sum(a< -zero_pp & b>zero_pp))
}
summarize_group <- function(panel,name,data,selected) {
  i <- which(selected & complete.cases(data))
  if (length(i)<minimum_loci) return(NULL)
  x <- data[i, ,drop=FALSE]
  chr <- genes$chrom[i]
  allowed <- n_distinct(chr)>=minimum_chromosomes
  ci <- if (allowed) chromosome_limits(chromosome_means(x,chr,draws)) else matrix(NA_real_,ncol(x),2L)
  stats <- data.frame(panel,group=name,n_selected=sum(selected),n=nrow(x),term=names(x),
        mean=colMeans(x),median=vapply(x,median,0),lo=ci[,1],hi=ci[,2],
        positive=colSums(x>zero_pp),negative=colSums(x< -zero_pp),row.names=NULL)
  correlations <- bind_rows(lapply(c("m","h","s","r"),function(mark)
       bind_rows(compare_pair(x,chr,mark,"pcKO","baKO",allowed),
                 compare_pair(x,chr,mark,"pcDev","baDev",allowed),
                 compare_pair(x,chr,mark,"wt","aC",allowed))))
  list(means=stats,ranks=data.frame(panel,group=name,n=nrow(x),correlations))
}

# 5. The test fold supplies the responses. Developmental selection
# for each trajectory was made in the opposite fold in 72d.
results <- list()
for (panel in names(panels)) {
  x <- values[[panel]]
  x$n <- NULL
  for (name in names(panels[[panel]])) {
    selected <- panels[[panel]][[name]]
    results[[paste(panel,name)]] <- summarize_group(panel,name,x,selected)
  }
}
means <- bind_rows(lapply(results,"[[","means"))
ranks <- bind_rows(lapply(results,"[[","ranks"))
print(filter(ranks,panel=="primary",group=="long_both",x=="pcKO"))
write_precise(means,file.path(tet_tables,"gene_groups.tsv.gz"))
write_precise(ranks,file.path(tet_tables,"gene_correlations.tsv.gz"))
cat(nrow(means),"group means and",nrow(ranks),"rank comparisons in",tet_tables,"\n")
