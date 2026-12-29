# 97_contact_discussion/section_97d01_gene_means.R
# Does the recurring adult DNA change belong to a gene or a position?
# HTML 18. Unit is one 5 kb bin by adult DNA batch, weighted by gene.
# Inputs from 38c and 38f1 are grid.rds, libraries and gene eligibility.
# Outputs under 97_contact_discussion/tables are gene_support.tsv.gz,
# gene_changes.tsv.gz and covariance.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d01_gene_means.R

suppressPackageStartupMessages(library(data.table))
source("38_gene_contacts/outcomes.R")
source("38_gene_contacts/scale_models.R")
source("shared/precision.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
tables <- "97_contact_discussion/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
grid <- readRDS(file.path(input,"grid.rds"))
genes <- fread(file.path(input,"scale_candidates.tsv.gz"))
pools <- fread(file.path(input,"libraries.tsv"))
example_gene <- "Kirrel3"
minimum <- 6L

# 1. Count distinct positions for each measured gene. The covariance
# and local prediction panels use different eligibility rules. Keep a
# row for a missing external RNA assignment, even with positive lab RNA.
stopifnot(!anyDuplicated(grid,by=c("chrom","start")),!anyDuplicated(genes$gene))
sizes <- grid[,.(positions=.N),by=.(chrom,gene)]
support <- merge(sizes,genes,by=c("chrom","gene"),all=TRUE)
conflicts <- support[is.na(bin_count) | is.na(positions) | bin_count!=positions]
if(nrow(conflicts)) {
  print(conflicts[1])
  stop("Gene identity or genomic support changed")
}
support[,covariance:=positions>=minimum]
support[,prediction:=covariance & reference]
print(support[,.(genes=.N,bins=sum(positions)),by=.(covariance,prediction)])
print(head(support[covariance & !prediction,.(gene_id,name,positions)]))
write_precise(support,file.path(tables,"gene_support.tsv.gz"))

# 2. Within a pool calculate H as a percent of typed M+H. In this
# chapter total modification T includes untyped modified calls. Compare
# the mutant with its sex and batch control before averaging the sexes.
adult <- pools[stage=="adult"]
stopifnot(identical(adult$offset,8:15),all(adult$batch==rep(1:2,4)),
          all(adult$condition==rep(c("control","mutant"),each=4)))
print(adult)
chemistry <- bin_chemistry(grid)
i <- which(grid$gene %in% support[name==example_gene,gene])[1]
print(grid[i,.(chrom,start,gene,n)])
print(cbind(adult[,.(sample_id,offset)],data.table(M=chemistry$M[i, ],H=chemistry$H[i, ],
                         T=chemistry$T[i, ],share=chemistry$F[i, ])))

# 3. A gene contributes the mean of its positions in each batch, plus
# the mean product of the two within-gene deviations. Each gene has one
# vote no matter how many bins cover it.
keep <- which(grid$gene %in% support[covariance==TRUE,gene])
measure_gene <- function(mark) {
  delta <- adult_batches(chemistry[[mark]])
  observed <- data.table(grid[keep,.(chrom,gene,start)],first=delta[keep,1],second=delta[keep,2])
  row <- observed[,.(positions=.N,batch1=mean(first),batch2=mean(second),
                    within=mean((first-mean(first))*(second-mean(second))),
                    product=mean(first*second)),by=.(chrom,gene)]
  row[,mark:=mark]
  row
}
changes <- rbindlist(lapply(c("F","H","M","T"),measure_gene))
changes <- merge(changes,support[,.(gene,gene_id,name)],by="gene")
print(changes[name==example_gene])
write_precise(changes,file.path(tables,"gene_changes.tsv.gz"))

# 4. Center the gene means in each batch before multiplying. The ratio
# of between-gene to total covariance is the fraction shown on the slide.
# Delete the same chromosome from the two batches for each genomic interval.
partition <- function(x) {
  between <- mean((x$batch1-mean(x$batch1))*(x$batch2-mean(x$batch2)))
  within <- mean(x$within)
  total <- mean(x$product)-mean(x$batch1)*mean(x$batch2)
  stopifnot(abs(between+within-total)<1e-10,total>0)
  c(between=between,within=within,total=total,fraction=between/total)
}
results <- changes[,{
  measures <- sapply(0:19,function(k) partition(.SD[chrom!=paste0("chr",k)]))
  interval <- genomic_interval(measures["fraction", ])
  list(genes=.N,bins=sum(positions),between=measures["between",1],
       within=measures["within",1],cross=measures["total",1],
       percent_between=100*interval[1],low=100*interval[2],high=100*interval[3])
},by=mark]
print(results)
write_precise(results,file.path(tables,"covariance.tsv"))
cat("Saved all measured genes and four covariance fractions in",tables,"\n")
