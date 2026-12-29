# 65_methylation_context/section_65m08_called_fractions.R
# Do gene bodies lead because each is well measured, or because most change strongly?
# Unit    A tested interval within a context and modification.
# Inputs  65m01 annotations, 65m02 counts, 65m03 and 65m03b model results.
# Outputs 65_methylation_context/tables/{context_summary,three_context_share,cre_block,
#         orthogonal_contrasts,precision_effect}.tsv and per_feature.rds.
# From research/R run   Rscript 65_methylation_context/section_65m08_called_fractions.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/information.R")
meta <- read_meta()
ids <- meta$sample_id
orthogonal <- pool_contrasts(meta)
nulls <- c("GxS","GxB","BxS","GxBxS")
annotations <- readRDS(file.path(tables,"annotated.rds"))
models <- readRDS(file.path(tables,"compact_models.rds"))
full <- readRDS(file.path(tables,"pool_models.rds"))
context_calls <- read.delim(file.path(tables,"context_calls.tsv"))
thresholds <- c(1,2,5)
cre_block <- c(30000000L,43000000L)

# 1. Inspect the first autosomal gene. The pooled binomial error
# assumes independent calls. Limma uses variation across DNA pools.
gene <- region_counts("genes")
gene <- gene[gene$Chromosome %in% autosomes,]
example <- models %>% filter(context=="genes",chrom_class=="auto",mark=="mc",method=="percent")
error <- error_scales(pool_matrix(gene,"mc",ids),pool_matrix(gene,"n",ids),orthogonal[,"G"],example)
print(head(data.frame(gene[c("name","num_contexts")],delta_pp=example$delta_pp,
                      binomial_se=error$binomial,pool_se=error$pool)))

# 2. Compare all calls using the same autosomes. The all-chromosome
# q-values and the original lowest-q gene summary remain separate.
summaries <- profiles <- contrasts <- linked <- differences <- list()
for (ctx in contexts) {
  rows <- region_counts(ctx)
  a <- rows$Chromosome %in% autosomes
  d <- rows[a,]
  annotation_rows <- annotations[[ctx]]
  n <- pool_matrix(d,"n",ids)
  membership <- context_calls %>% filter(context==context_label(ctx),mark=="mc")
  r <- data.frame(context=ctx,annotated=nrow(annotation_rows),
      annotated_auto=sum(annotation_rows$Chromosome %in% autosomes),
      tested=nrow(rows),tested_auto=nrow(d),tested_X=sum(rows$Chromosome=="X"),
      tested_Y=sum(rows$Chromosome=="Y"),cpgs_auto=sum(d$num_contexts),median_cpgs=median(d$num_contexts),
      median_width_bp=median(d$End-d$Start),median_cpg_depth=median(significant_digits(d$mean_coverage,12)),
      median_calls_per_feature=median(rowSums(n)),lab_fig03a_mc_dedup_n=membership$genes_dedup_rows,
      lab_fig03a_mc_dedup_sig=membership$genes_dedup_sig)
  block <- d$Chromosome=="8" & d$End>cre_block[1] & d$Start<cre_block[2]
  for (chem in marks) {
    key <- paste(ctx,chem)
    count <- pool_matrix(d,chem,ids)
    f <- count/n
    ctrl <- 100*average_four(f[,orthogonal[,"G"]<0])
    r[[paste0("ctrl_",chem,"_pct")]] <- median(ctrl)
    q <- lab_probabilities(rows,chem)
    lab_all <- q$archive<.05
    lab <- q$auto<.05
    b <- paste0("lab_",chem,"_")
    r[[paste0(b,"sig_allchrom")]] <- sum(lab_all)
    r[[paste0(b,"pct_allchrom")]] <- 100*mean(lab_all)
    for (chr in c("X","Y")) r[[paste0(b,"sig_",chr)]] <- sum(lab_all & rows$Chromosome==chr)
    r[[paste0(b,"sig_auto")]] <- sum(lab)
    r[[paste0(b,"pct_auto")]] <- 100*mean(lab)
    r[[paste0(b,"up_auto")]] <- sum(lab & d[[paste0(chem,"_delta")]]>0)
    idx <- which(models$context==ctx & models$chrom_class=="auto" & models$mark==chem)
    for (method in c("edgeR","asin")) {
      fit <- models[idx[models$method[idx]==method],]
      stopifnot(identical(d$row,fit$row))
      called <- fit$q<.05
      label <- paste0(method,"_",chem,"_")
      r[[paste0(label,"sig_auto")]] <- sum(called)
      r[[paste0(label,"pct_auto")]] <- 100*mean(called)
      r[[paste0(label,"up_auto")]] <- sum(called & fit$beta>0)
      if (method=="asin") angular <- called else paired <- called
    }

    # 3. Compare raw genotype changes to the pooled distribution of
    # four interaction contrasts on the same rows. Each has four pools
    # per side, but all use the same mice and are statistically dependent.
    genotype <- pool_contrast(f,orthogonal[,"G"])
    noise <- apply(orthogonal[,nulls],2,function(v) pool_contrast(f,v))
    for (threshold in thresholds) {
      r[[paste0(chem,"_absdelta_ge",threshold,"_pct")]] <- 100*mean(abs(genotype)>=threshold)
      r[[paste0(chem,"_null_ge",threshold,"_pct")]] <- 100*mean(abs(noise)>=threshold)
    }
    r[[paste0(chem,"_median_absdelta_pp")]] <- median(abs(genotype))
    r[[paste0(chem,"_median_absnull_pp")]] <- median(abs(noise))
    support <- idx[models$method[idx]=="percent"]
    stopifnot(all(models$row[support]==d$row),max(abs(full$delta_pp[support]-genotype))<1e-9)
    error <- error_scales(count,n,orthogonal[,"G"],models[support,])
    exact <- error_scales(count,n,orthogonal[,"G"],full[support,])
    r[paste0(chem,"_",names(error$summary))] <- as.list(error$summary)
    differences[[key]] <- data.frame(context=ctx,mark=chem,metric=names(error$summary),
      before=unname(exact$summary),after=unname(error$summary),delta=unname(error$summary-exact$summary))

    # 4. The historical field pool_call denotes angular limma.
    # Save edgeR separately. This distinction matters in panel C.
    profiles[[key]] <- data.frame(context=ctx,mark=chem,row=d$row,logN=log10(rowSums(n)),
      sites=d$num_contexts,width=d$End-d$Start,ctrl,delta=genotype,se_bin=error$binomial,
      se_pool=error$pool,lab_call=as.integer(lab),pool_call=as.integer(angular),
      edgeR_call=as.integer(paired),chrom=d$Chromosome,start=d$Start,end=d$End)
    r[[paste0(chem,"_cre_block_n")]] <- sum(block)
    r[[paste0(chem,"_cre_block_lab_pct")]] <- 100*mean(lab[block])
    r[[paste0(chem,"_cre_block_pool_pct")]] <- 100*mean(angular[block])
    r[[paste0(chem,"_outside_pool_pct")]] <- 100*mean(angular[!block])
    if (chem=="mc" && ctx %in% contexts[1:4]) linked[[ctx]] <- data.frame(context=ctx,n_block=sum(block),
           pct_block=100*mean(lab[block]),pct_elsewhere=100*mean(lab[!block]))
  }
  summaries[[ctx]] <- r

  # 5. Retain all seven orthogonal comparisons on autosomes and X,
  # including total modified CG. Only complete fractions enter.
  for (group in c("auto","X")) for (chem in c(marks,"modc")) {
    where <- if (group=="X") rows$Chromosome=="X" else a
    fraction <- mark_fraction(rows[where,],chem,ids)
    measured <- fraction[complete.cases(fraction),]
    for (term in colnames(orthogonal)) {
      value <- pool_contrast(measured,orthogonal[,term])
      contrasts[[length(contrasts)+1L]] <- data.frame(context=ctx,cls=group,mark=chem,contrast=term,
        n=length(value),mean_pp=mean(value),rms_pp=sqrt(mean(value^2)),median_abs_pp=median(abs(value)),
        ge1_pct=100*mean(abs(value)>=1),ge2_pct=100*mean(abs(value)>=2),ge5_pct=100*mean(abs(value)>=5))
    }
  }
}
summary <- bind_rows(summaries)
print(summary %>% select(context,tested_auto,lab_mc_pct_auto,edgeR_mc_pct_auto,asin_mc_pct_auto))
write_precise(summary,file.path(tables,"context_summary.tsv"))
saveRDS(bind_rows(profiles),file.path(tables,"per_feature.rds"))
write_precise(bind_rows(contrasts),file.path(tables,"orthogonal_contrasts.tsv"))
write_precise(bind_rows(linked),file.path(tables,"cre_block.tsv"))
write_precise(bind_rows(differences),file.path(tables,"precision_effect.tsv"))

# 6. Report the share of calls in genes, shores and shelves. Overlap
# means an annotation row can repeat evidence from another context.
share <- list()
for (chem in marks) {
  fields <- c(paste0("lab_",chem,"_sig_allchrom"),paste0(c("lab","edgeR","asin"),"_",chem,"_sig_auto"))
  for (field in fields) {
    calls <- summary[[field]]
    top <- sum(calls[summary$context %in% c("genes","shores","shelves")])
    share[[field]] <- data.frame(mark=chem,count=field,total=sum(calls),genes_shores_shelves=top,
                                 share_pct=100*top/sum(calls))
  }
}
print(bind_rows(share))
write_precise(bind_rows(share),file.path(tables,"three_context_share.tsv"))
cat("Saved six context profiles and",length(contrasts),"contrasts in",tables,"\n")
