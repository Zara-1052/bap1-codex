# 29_k36/section_29k06_earlier_gene_profile.R
# Why do the earlier gene correlations have very different denominators?
# Unit    a symbol in the historical 20,915-gene DNA profile
# Inputs  29k04 individual peak nominations, 70c2 historical gene ratios and laboratory multi-mark file
# Outputs 29_k36/tables/legacy/ regenerated gene profiles, nominations outside DNA panel and pairwise correlations
# From research/R in mariner_env run
# Rscript 29_k36/section_29k06_earlier_gene_profile.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
out <- "29_k36/tables/legacy"
paths <- fread(file.path(out,"old_paths.tsv"))
nominations <- fread(file.path(out,"nominated_peaks.tsv.gz"))
gene_table <- "70_purkinje/historical/binary64/demethylation_ratio_all_genes.tsv"
ratio <- fread(gene_table,sep="\t")
extra <- fread(paths[key=="multi",path],sep="\t")
stopifnot(!anyDuplicated(ratio$gene),!anyDuplicated(extra$gene),!anyDuplicated(nominations,by=c("gene","mark")))

# 29k06.1  Start with a common DNA panel and two separate peak assignments ----
# A missing nomination means there is no qualifying annotated peak
# for this gene. The H3K36me2 search only considered FDR below 0.05.
profile <- ratio[,.(gene,mc_diff,mc_sig,hmc_diff,hmc_sig,delta_ratio,dmr_status,chromatin_state)]
outside <- nominations[!ratio,on="gene"]
print(outside[,.N,by=mark])
write_precise(outside,file.path(out,"outside_dna_panel.tsv.gz"))
for (label in c("me3","me2")) {
  x <- nominations[mark==label,.(gene,fold,fdr,n_peaks)]
  setnames(x,c("fold","fdr","n_peaks"),paste0(label,c("_fold","_fdr","_n_peaks")))
  profile <- merge(profile,x,by="gene",all.x=TRUE,sort=FALSE)
}
marks <- extra[,.(gene,k119ub_fold,k27me3_fold,k27ac_fold,atac_fold)]
combined <- merge(profile,marks,by="gene",all.x=TRUE,sort=FALSE)
stopifnot(identical(combined$gene,ratio$gene))
print(combined[,.(n=.N),by=.(me2_measured=!is.na(me2_fold),me3_measured=!is.na(me3_fold))])
# The older H3K36 tables used 'Other' for the residual class. The
# later DNA table calls exactly those genes 'Unmarked'. Preserve both
# vocabularies and the original gene keys. No predictor uses this label.
state_names <- combined[,.(gene,from_70c2=chromatin_state)]
state_names[,old_name:=fifelse(from_70c2=="Unmarked","Other",from_70c2)]
fwrite(state_names,file.path(out,"state_names.tsv.gz"),sep="\t")
write.table(combined,file.path(out,"current_state_names.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
combined[,chromatin_state:=state_names$old_name]
print(state_names[,.N,by=.(from_70c2,old_name)])
# The historical laboratory table used the R text export and the
# later program read those values with its default decimal decoder.
write.table(combined,file.path(out,"combined_profile.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
d <- as.data.table(tsv_decimal(file.path(out,"combined_profile.tsv")))
metadata <- as.data.table(tsv_decimal(paths[key=="multi",path],c("gene","chr","start","end","k119ub_fdr")))
keys <- merge(d,metadata,by="gene",all.x=TRUE,sort=FALSE)
stopifnot(identical(keys$gene,d$gene),!anyNA(keys$chr))
saveRDS(keys,file.path(out,"assigned_markers.rds"))

# 29k06.2  Rank each pair on the genes measured in both assays ----
# Re-ranking matters. A full-panel rank restricted to the pairwise
# overlap would give a different Spearman correlation.
fields <- c("mc_diff","hmc_diff","delta_ratio","me3_fold","me2_fold","k119ub_fold",
            "k27me3_fold","k27ac_fold","atac_fold")
values <- as.matrix(keys[,..fields])
available <- is.finite(values)
n <- crossprod(available)
rho <- cor(values,method="spearman",use="pairwise.complete.obs")
rho[n<10L] <- NA_real_
print(n)
print(round(rho,3))
write_precise(data.table(index=rownames(n),as.data.table(n)),file.path(out,"old_corr_n.tsv"))
write_precise(data.table(index=rownames(rho),as.data.table(rho)),file.path(out,"correlations.tsv"))
cat("Saved regenerated profile and observed-pair denominators under",out,"\n")
