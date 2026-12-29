# 29_residue/section_29re08_local_and_distant_marks.R
# Do the three-marker genes show the same changes at promoters and gene interiors?
# Unit    a library-specific rate per eligible gene and each of three disjoint positional definitions
# Inputs  29re07 positional eligibility and 29c12 gene fragment counts including the additional H2AK119ub comparison
# Outputs 29_residue/tables/ residue_genes_initial_locations.tsv, residue_genes_ub_locations.tsv and gene_profiles.rds
# From research/R in mariner_env run
# Rscript 29_residue/section_29re08_local_and_distant_marks.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_arms.R")
out <- residue_root
marks <- c("early","adult","ac","me1","ub")
initial <- fread(file.path(out,"gene_annotations_initial.tsv"))
located <- initial[at_701==TRUE]

# 29re08.1  Recount adult H3K27me3 on the same local measurement ----
# Three measurements share a gene ID. The local window is 4,001
# bp, the promoter 2,000 bp and the interior has a gene-specific
# retained width. Compare rates per kb per million fragments.
profiles <- list(adult=location_rates("adult",located))
example <- which(located$confirmed=="higher")[1L]
print(located[example,.(landmark,gene,chrom,start,end,ctrl_total,mut_total)])
print(cbind(profiles$adult$meta[,.(key,condition,map30)],
      as.data.table(lapply(profiles$adult$values,function(z)z[example,]))))
for (mark in setdiff(marks,"adult")) profiles[[mark]] <- location_rates(mark,located)
saveRDS(list(ensembl=located$ensembl,profiles=profiles),file.path(out,"gene_profiles.rds"))

# 29re08.2  Subtract the control value after logging each library's rate ----
# A change is mutant minus control. Leave all six location and
# response fields missing for each marker outside this subset.
for (phase in periods) {
  d <- fread(file.path(out,paste0("gene_annotations_",phase,".tsv")))
  measured <- if (phase=="initial") setdiff(marks,"ub") else marks
  index <- match(located$ensembl,d$ensembl)
  stopifnot(!anyNA(index),!anyDuplicated(index),identical(index,which(d$at_701)))
  for (mark in measured) for (region in gene_regions) {
    y <- profiles[[mark]]$values[[region]]
    z <- historical_log(y+.025)
    n <- ncol(z)%/%2L
    first <- z[,seq_len(n)]
    second <- z[,n+seq_len(n)]
    names <- paste(mark,region,c("ctrl","delta"),sep="_")
    d[index,(names):=list(rowMeans(first),rowMeans(second-first))]
  }
  print(d[at_701==TRUE,.(genes=.N,local=mean(adult_local_delta),tss=mean(adult_tss_delta),
          interior=mean(adult_interior_delta)),by=.(higher=confirmed=="higher")])
  path <- file.path(out,paste0("residue_genes_",phase,"_locations.tsv"))
  write_precise(d,path)
  cat("Saved",nrow(d),"genes and",nrow(located),"genes with complete profiles in",path,"\n")
}
