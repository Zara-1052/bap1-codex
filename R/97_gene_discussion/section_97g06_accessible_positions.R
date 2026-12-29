# 97_gene_discussion/section_97g06_accessible_positions.R
# Is the peak difference sensitive to which comparison CpGs are accessible?
# Slide 28, HTML 14. Unit is the same gene measured with two CpG masks.
# Inputs are 38l1 direct region means, with and without ATAC overlap.
# Outputs in 97_gene_discussion/tables are accessible_genes.tsv.gz,
# accessible_effects.tsv and accessible_changes.tsv.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g06_accessible_positions.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("38_gene_contacts/scale_models.R")
setDTthreads(1L)
tables <- "97_gene_discussion/tables"
data <- readRDS("38_gene_contacts/tables/direct_regions.rds")

# 1. Hold gene identities fixed and vary only CpG eligibility. Include
# genes with ten ATAC-covered CpGs inside gain peaks and ten elsewhere.
# Mutant signal contributed to calling ATAC intervals, so restricting
# to accessible sites is a sensitivity analysis.
full <- data[test=="all" & fold=="all"]
accessible <- data[test=="ATAC" & fold=="all"]
keys <- c("gene","gene_id","arm")
index <- full[accessible,on=keys,which=TRUE]
if(anyNA(index)) {
  print(accessible[which(is.na(index))[1]])
  stop("Missing unrestricted gene or region")
}
stopifnot(!anyDuplicated(index),all(accessible$sites>=10),all(accessible$sites<=full$sites[index]))
matched <- full[index]
cat(uniqueN(full$gene),"genes before and",uniqueN(matched$gene),"after fixing support\n")

# 2. Measure mutant minus control 5hmCG separately for each arm.
# Compare the change in the two effects, a direct within-gene contrast.
adult_H <- function(d) {
  pools <- as.matrix(d[,paste0("H",0:7),with=FALSE])
  rowMeans(pools[,5:8]-pools[,1:4])
}
sites <- accessible[,.(chrom,gene,gene_id,arm,ATAC_sites=sites)]
sites[,all_sites:=matched$sites]
sites[,all:=adult_H(matched)]
sites[,ATAC:=adult_H(accessible)]
print(head(sites))
write_precise(sites,file.path(tables,"accessible_genes.tsv.gz"))
long <- melt(sites,id.vars=c("chrom","gene","gene_id","arm"),measure.vars=c("all","ATAC"),
             variable.name="selection",variable.factor=FALSE)
paired <- dcast(long,selection+chrom+gene+gene_id~arm,value.var="value")
stopifnot(!anyNA(paired))
paired[,difference:=inside-rest]

# 3. Recalculate the average after excluding each chromosome. Compare
# the observed contrast with the one from ATAC-only CpGs of the same genes.
accessible_summary <- function(x) {
  values <- c("inside","rest","difference")
  results <- lapply(values,function(arm) {
    z <- x[[arm]]
    omit <- vapply(paste0("chr",1:19),function(chr) mean(z[x$chrom!=chr]),0)
    interval <- genomic_interval(c(mean(z),omit))
    data.table(arm,genes=nrow(x),effect=interval[1],lo=interval[2],hi=interval[3])
  })
  rbindlist(results)
}
effects <- paired[,accessible_summary(.SD),by=selection]
delta <- dcast(effects,arm~selection,value.var="effect")
delta[,change:=ATAC-all]
print(effects)
print(delta)
write_precise(effects,file.path(tables,"accessible_effects.tsv"))
write_precise(delta,file.path(tables,"accessible_changes.tsv"))
cat("Saved the two definitions on identical gene support in",tables,"\n")
