# 29_coding/section_29c24_gene_influence.R
# Is the within-gene H3K27me3 contrast concentrated in a few highly marked genes?
# Unit    a retained gene's share of each high and low signal and the effect of omitting that gene
# Inputs  29c15 signals, 29c17 orientation weights, 29c22 peak coverage and 29c14 coding effects
# Outputs 29_coding/tables/within_influence_genes.tsv and within_influence_components.tsv.gz
# From research/R in mariner_env run
# Rscript 29_coding/section_29c24_gene_influence.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_influence.R")
out <- study_tables
profiles <- load_blocks("map30")
d <- profiles$blocks
peaks <- fread(file.path(out,"within_influence_peaks.tsv.gz"))
weights <- block_assignments(d,orientation_weights())
parts <- gene_terms(d,weights)
genes <- parts$genes
sum_by <- parts$sum_by
stopifnot(identical(peaks$block,d$block),nrow(genes)==1451L)
assays <- c("adult","early","me1","ac","k36")

# 29c24.1  Separate peaks in selected blocks from peaks elsewhere ----
# A gene is represented on both sides. A peak at any selected
# position is a weaker exclusion than a peak anywhere in its interior.
used <- rowSums(weights)>0
genes[,blocks_any:=sum_by(used)]
genes[,all_blocks:=sum_by(d$internal)]
for (name in c("adult_ctrl_bp","adult_mut_bp","adult_ever","adult_new","ac_ever","ub_ever")) {
  present <- peaks[[name]]>0
  genes[,(paste0(name,"_any")):=sum_by(used & present)>0]
  genes[,(paste0(name,"_all")):=sum_by(d$internal & present)>0]
}
print(genes[,.(genes=.N,total=sum(mass)),by=.(adult_ever_any,adult_ever_all)])
print(genes[1L])

# 29c24.2  Partition each observed log ratio and omit one gene at a time ----
# The logarithmic mean allocates the pooled library ratio exactly.
# Omitting a gene tests a different quantity, the change in the
# remaining ratio after its contributions to both arms are removed.
signals <- pieces <- list()
for (assay in assays) {
  y <- profiles$signal[[assay]]
  arms <- gene_arms(y,weights,sum_by)
  signals[[assay]] <- arms
  means <- (arms[,1L,]+arms[,2L,])/genes$mass/2
  n <- ncol(means)%/%2L
  mark_values <- list(amount=rowMeans(means),control=rowMeans(means[,seq_len(n)]),
                      mutant=rowMeans(means[,n+seq_len(n)]))
  components <- gene_components(arms)
  contrast <- mean(components$total[n+seq_len(n)]-components$total[seq_len(n)])
  mark_values$contribution <- group_change(components$signed)
  mark_values$deletion <- group_change(components$deleted)-contrast
  pseudo <- if (assay=="k36") 1 else .025
  normalized <- sum_by((weights[,1L]-weights[,2L])*log2(y+pseudo))/genes$mass
  mark_values$meanlog <- group_change(normalized)
  if (assay %in% c("adult","early")) for (half in names(halves)) {
    mark_values[[paste0("baseline_",half)]] <- rowMeans(means[,halves[[half]][1:2]])
  }
  genes[,(paste0(assay,"_",names(mark_values))):=mark_values]
  cat(assay,"pooled delta",contrast,"sum of allocated deltas",sum(mark_values$contribution),"\n")
  for (arm in c("high","low")) {
    sample <- as.data.table(arms[,arm,])
    stopifnot(identical(names(sample),profiles$samples[[assay]]$key))
    pieces[[paste(assay,arm)]] <- cbind(genes[,.(id,mass)],sample,data.table(mark=assay,arm))
  }
}
for (metric in c("deletion","contribution","meanlog")) {
  difference <- genes[[paste0("adult_",metric)]]-genes[[paste0("early_",metric)]]
  genes[,(paste0("interaction_",metric)):=difference]
}
full <- fread(file.path(out,"coding_methyl_forms.tsv.gz"))
fields <- c("me1","adult","q_me1","q_adult","early","adult_lfc","adult_q","early_lfc","interaction_lfc")
idx <- match(genes$id,full$id)
stopifnot(!anyNA(idx))
genes[,(paste0("gene_",fields)):=full[idx,fields,with=FALSE]]
genes[,adult_rank:=rank(-abs(adult_deletion),ties.method="first")]
genes[,interaction_rank:=rank(-abs(interaction_deletion),ties.method="first")]
print(genes[order(adult_rank)][1:10,.(name,chrom,mass,adult_amount,adult_contribution,adult_deletion,adult_new_any)])
write_precise(genes,file.path(out,"within_influence_genes.tsv"))
write_precise(rbindlist(pieces,use.names=TRUE,fill=TRUE),file.path(out,"within_influence_components.tsv.gz"))
saveRDS(list(genes=genes,signals=signals,samples=profiles$samples),file.path(out,"gene_influence.rds"))
cat("Saved measured and deleted responses in",out,"\n")
