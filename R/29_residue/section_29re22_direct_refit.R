# 29_residue/section_29re22_direct_refit.R
# Can the comparison among genes losing both methyl marks be reproduced from direct source values?
# Unit    one three-marker classification per gene and partition, then the pooled RNA response
# Inputs  29re21 independent measurements, 29re13–17 split registry and 10 adjusted and normalized RNA
# Outputs 29_residue/tables/ residue_refit partitions, groups and gene weights, plus separate per-split weights
# From research/R in mariner_env run
# Rscript 29_residue/section_29re22_direct_refit.R

library(data.table)
setDTthreads(1L)
source("29_residue/direct_refit.R")
out <- residue_root
d <- fread(file.path(out,"residue_recount_values.tsv.gz"))
initial <- selected_gene("initial")
plans <- fread(file.path(out,"residue_increment_partitions.tsv.gz"))[contrast=="K36me2" & method=="plus"]
codes <- fread(file.path(out,"residue_rotation_codes.tsv.gz"))
rna <- "10_rna/tables"
meta <- fread(file.path(rna,"public_rnaseq_biology.tsv"),colClasses="character")
input <- fread(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv"))
adult <- fread(file.path(rna,"salmon_joint_adjusted_adult_genotype.tsv"))[match(d$id10,gene_id)]
stopifnot(nrow(plans)==144L,!anyDuplicated(plans$split),!anyDuplicated(plans,by=c("me1","di","tri")),
           identical(d$id10,codes$id10),identical(d$landmark,initial$landmark),identical(adult$gene_id,d$id10))

# 29re22.1  Restore control expression and full marker changes ----
# Use normalized gene counts, distinct from the window coverage
# in the site study. The log includes a 0.5 count offset.
counts <- log2(.5+as.matrix(input[match(d$id10,gene_id),meta$accession,with=FALSE]))
training <- match(paste0("RNAseqLateCtrl",c(1L,2L,4L)),meta$public_name)
d[,gene_control:=rowMeans(counts[,training])]
loss <- adult[,!is.na(padj) & padj<.05 & log2FoldChange<0]
di <- paired_change(d,"k36me2",6L)
tri <- paired_change(d,"k36me3",6L)
me1 <- paired_change(d,"me1",4L)
d[,all_me1:=rowMeans(me1)]
d[,all_tri:=rowMeans(tri)]
stopifnot(all(adult$in_model),identical(loss,initial$adult_genotype_down),
    max(abs(d$gene_control-initial$gene_control),abs(d$all_me1-initial$all_me1),
       abs(d$all_tri-initial$all_tri),abs(rowMeans(di)-initial$all_k))<2e-6)
for (gt in c("ctrl","mut")) {
  columns <- paste0("adult_",gt,"_",1:4,"_N")
  stopifnot(all(rowSums(d[,..columns])==initial[[paste0(gt,"_total")]]))
}

# 29re22.2  Reclassify and refit 144 times ----
# The common restriction requires a drop in H3K27me1 and
# H3K36me3 in both sets. A control may fail the K36me2
# rise without meeting the opposite decline cutoff.
weights <- array(0,c(nrow(d),2L,nrow(plans)))
rows <- list()
for (i in seq_len(nrow(plans))) {
  plan <- plans[i]
  group <- direct_profile(di,tri,me1,plan)
  code <- group$code
  stopifnot(identical(code,codes[[paste0("code_",plan$split)]]))
  w <- direct_weights(d,group)
  weights[,,i] <- w
  size <- 1/colSums(w^2)
  fit <- direct_age(w,counts,meta)
  expected <- c(plan$early,plan$adult,plan$age,plan$upper_ess,plan$lower_ess)
  delta <- abs(c(fit$estimate,size)-expected)
  if (max(delta)>=2e-5) stop("Revisit partition ",plan$split)
  rows[[i]] <- cbind(plan[,.(split,me1,di,tri,check)],uses_H3K36me2_index4=group$uses4,
        upper=sum(code==7),comparison=sum(code==6),down_high=sum(loss & code==7),down_low=sum(loss & code==6),
        early=fit$estimate[1],adult=fit$estimate[2],age=fit$estimate[3],
        maximum_difference=max(delta),max_change_error=max(delta[1:3]))
}
partitions <- rbindlist(rows)
print(partitions[1L])
write_precise(partitions,file.path(out,"residue_refit_partitions.tsv"))
saveRDS(weights,file.path(out,"refit_split_weights.rds"))

# 29re22.3  Omit the K36me2 library-number sensitivity pair ----
# Only the 48 assignments with pair four used for K36me3
# survive this restriction. This changes enrollment and weighting.
result <- summarize_refit(weights,partitions,d,counts,meta,loss)
print(result$effects)
write_precise(result$effects,file.path(out,"residue_refit_groups.tsv"))
write_precise(result$weights,file.path(out,"residue_refit_weights.tsv"))
saveRDS(list(d=d,plans=plans,di=di,tri=tri,me1=me1,loss=loss,counts=counts,meta=meta),
        file.path(out,"recount_panel.rds"))
cat("Saved",nrow(d)*nrow(plans),"repeated classifications and",nrow(plans),"direct fits in",out,"\n")
