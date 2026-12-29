# 65_gst_scale/section_65gs16_weighted_peaks.R
# Does a typical gene with no significant GST peak have a negative weighted effect?
# Unit    One named gene with at least one positive-weight peak.
# Inputs  February annotation, original section 59 gene table, 65p03 corrected gene universe,
#         65gs08 autosomal models.
# Outputs 65_gst_scale/tables/ weighted_gene_inputs.rds, original_weighted_values.tsv.gz,
#         excluded_gene_rows.tsv, sec75_scales.tsv, sec75_reconstruction.tsv
#         and alternative_weights.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs16_weighted_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
lab <- read_results("feb",c(key,"SYMBOL","Conc","Fold","FDR","Conc_mut","Conc_ctrl"))
gene_table <- read.delim(file.path(lab_tables,"59_quadrant_master.tsv"),quote="",check.names=FALSE)
corrected <- read.delim("65_methylation_panels/tables/59_quadrant_master_corrected.tsv.gz")
models <- subset(read_scale("deseq_summary.tsv"),set=="fall2025")
classes <- c("Has UP peak(s)","Has DOWN peak(s) only","No significant peaks")
labels <- c("Has UP","Has DOWN only","No sig")
alpha <- .05

# 1. A symbol can have several peaks in both directions. The first
# significant gain takes priority over any losses for classification.
# The weighted mean then uses all finite positive-weight peaks,
# including those without a significant call. Conc is already log2.
peak_status <- function(fold,q) ifelse(q<alpha,ifelse(fold>0,"UP","DOWN"),"NS")
gene_values <- function(symbol,fold,weight,status) {
  named <- !is.na(symbol) & nzchar(symbol)
  used <- named & is.finite(fold) & is.finite(weight) & weight>0
  genes <- unique(symbol[used])
  index <- match(symbol,genes)
  up <- tabulate(index[named & status=="UP"],nbins=length(genes))>0
  down <- tabulate(index[named & status=="DOWN"],nbins=length(genes))>0
  cls <- classes[ifelse(up,1L,ifelse(down,2L,3L))]
  v <- rowsum(cbind(n=1,weight=weight[used],sum=fold[used]*weight[used]),index[used])
  stopifnot(identical(as.integer(rownames(v)),seq_along(genes)))
  data.frame(gene=genes,cls,n=v[,"n"],weight=v[,"weight"],fold=v[,"sum"]/v[,"weight"],
             both=up & down,row.names=NULL)
}
status <- peak_status(lab$Fold,lab$FDR)
all <- gene_values(lab$SYMBOL,lab$Fold,lab$Conc,status)
master <- gene_table %>% filter(!is.na(mecp2_mean_fold)) %>% dplyr::select(gene,mecp2_mean_fold)
stopifnot(!anyDuplicated(master$gene))
missing <- anti_join(master,all,by="gene")
available <- inner_join(master,all,by="gene",relationship="one-to-one")
print(missing)
cat(nrow(master),"master rows with values,",nrow(available),"recovered,",
    "largest difference",max(abs(available$fold-available$mecp2_mean_fold)),"\n")
print(table(all$cls))
print(table(available$cls))
write_precise(missing,file.path(scale_tables,"excluded_gene_rows.tsv"))

# 2. Compare the shrunken coefficient to the difference of group
# log concentrations. A simple average here still uses only the
# positive-Conc observations. Also show the alternative linear
# concentration weighting used by 65p02 and the corrected universe.
unshrunk <- lab$Conc_mut-lab$Conc_ctrl
variants <- list(weighted=gene_values(lab$SYMBOL,unshrunk,lab$Conc,status),
                 unweighted=gene_values(lab$SYMBOL,unshrunk,as.integer(lab$Conc>0),status),
                 linear=gene_values(lab$SYMBOL,lab$Fold,2^lab$Conc,status),
                 unweighted_all=gene_values(lab$SYMBOL,lab$Fold,rep(1,nrow(lab)),status))
for (field in names(variants)) {
  g <- variants[[field]]
  available[[field]] <- g$fold[match(available$gene,g$gene)]
}
stopifnot(!anyNA(available$weighted),!anyNA(available$unweighted))
print(head(available))
write_precise(available,file.path(scale_tables,"original_weighted_values.tsv.gz"))
report <- available %>% group_by(cls) %>% summarise(n=n(),median_lab_fold=median(mecp2_mean_fold),
   median_recomputed_shrunk=median(fold),median_unshrunk_concweighted=median(weighted),
   median_unshrunk_unweighted=median(unweighted),frac_neg_shrunk=mean(fold<0),
   frac_neg_unshrunk=mean(weighted<0),.groups="drop") %>% mutate(gene_class=labels[match(cls,classes)])
print(report)
write_precise(report,file.path(scale_tables,"sec75_reconstruction.tsv"))

summarize_set <- function(x,eligible,label) {
  use <- x$gene %in% eligible
  bind_rows(lapply(c(classes,"all genes with peaks"),function(cls) {
    k <- if(cls=="all genes with peaks") use else use & x$cls==cls
    data.frame(analysis=label,cls,n_genes=sum(k),median=median(x$fold[k]),frac_negative=mean(x$fold[k]<0))
  }))
}
alternatives <- list()
for (name in c("historical","linear","unweighted_all")) {
  d <- if (name=="historical") all else variants[[name]]
  for (id in c("original","corrected","all")) {
    members <- switch(id,original=master$gene,corrected=corrected$gene,all=d$gene)
    alternatives[[paste(id,name)]] <- summarize_set(d,members,paste(id,name))
  }
}
write_precise(bind_rows(alternatives),file.path(scale_tables,"alternative_weights.tsv"))

# 3. Hold the autosomal symbol universe and laboratory classes fixed
# when changing the count model. Then let each model determine the
# peak classes. Class changes and within-class location shifts differ.
peaks <- gst_region("feb")
lab_status <- peak_status(peaks$Fold,peaks$FDR)
original <- gene_values(peaks$SYMBOL,peaks$Fold,peaks$Conc,lab_status)
eligible <- intersect(original$gene,master$gene)
means <- gene_values(peaks$SYMBOL,peaks$Conc_mut-peaks$Conc_ctrl,peaks$Conc,lab_status)
summaries <- list(summarize_set(all,master$gene,"lab_Fold_all_chrom_qm_genes"),
                  summarize_set(original,eligible,"lab_Fold_autosomal"),
                  summarize_set(means,eligible,"lab_ConcDiff_unshrunk_autosomal"))
by_model <- list()
for (id in models$id) {
  fit <- read_scale(file.path("models",paste0(id,".rds")))$table
  stopifnot(identical(fit$peak_id,peaks$peak_id))
  own <- peak_status(fit$log2FC,fit$padj)
  fixed <- gene_values(peaks$SYMBOL,fit$log2FC,peaks$Conc,lab_status)
  changed <- gene_values(peaks$SYMBOL,fit$log2FC,peaks$Conc,own)
  stopifnot(identical(fixed$gene,changed$gene))
  by_model[[id]] <- data.frame(fixed,assigned=changed$cls,eligible=fixed$gene %in% eligible)
  summaries[[paste(id,"static")]] <- summarize_set(fixed,eligible,paste0(id,"__lab_classes"))
  summaries[[paste(id,"refit")]] <- summarize_set(changed,eligible,paste0(id,"__own_classes"))
}
summary <- bind_rows(summaries)
print(subset(summary,cls=="No significant peaks"))
write_precise(summary,file.path(scale_tables,"sec75_scales.tsv"))
saveRDS(list(all=all,variants=variants,master=master,autosomal=original,eligibility=eligible,models=by_model),
        file.path(scale_tables,"weighted_gene_inputs.rds"))
cat("Saved gene classes, weight totals and effects in",scale_tables,"\n")
