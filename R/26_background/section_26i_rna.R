# 26_background/section_26i_rna.R
# Do genes in quiet windows with more H2AK119ub also show RNA changes?
# Unit: a gene's sex- and age-adjusted adult RNA log2 fold change.
# Inputs: 10 RNA estimates, 26c mean maps, 26h PC1 means, control ac
# and full-width ub-gain peaks. All coordinates are 0-based half-open.
# Outputs: tables/rna/ joined genes, unmatched rows, quintiles, models,
# chromosome-clustered intervals and the alternative endpoint definition.
# Working directory: research/R
# Rscript 26_background/section_26i_rna.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
folder <- "26_background/tables/maps"
out <- file.path(peak_result_dir("26_background","tables"),"rna")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
genes_file <- Sys.getenv("BAP1_MAP_GENES","10_rna/tables/salmon_adult_adjusted_genes.tsv")
if(nzchar(Sys.getenv("BAP1_MAP_TARGET"))) {
  out <- Sys.getenv("BAP1_MAP_TARGET")
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
}
genes <- fread(genes_file,na.strings=c("NA",""))
ub <- fread(file.path(folder,"regional_maps_1mb_mean.tsv.gz"))[,.(chrom,mb,ub_map=H2AK119ubLate)]
regions <- fread(file.path(folder,"map_by_class.tsv.gz"))[mark=="ub"]
pc <- fread(file.path(folder,"pc_means.tsv"))[,.(chrom,mb,adult_ctrl,adult_change)]
ac <- read_bed("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
up <- full_peak_bed(file.path(repos,"early-modality/data/PI/adult/K119ub_fullpeak_up.bed"))
flank <- 5000L
threshold <- .05

# 26i.1  Assign one genomic window per gene, preserving all exclusions ----
# RNA and interval rows must each have a unique key before the many-to-one
# join. A gene crossing a window edge contributes only at its midpoint.
stopifnot(!anyDuplicated(genes$gene_id),!anyDuplicated(ub,by=c("chrom","mb")))
genes[,reason:=fcase(!chrom %in% mouse_autosomes,"nonautosomal",
  !in_model,"outside model",!is.finite(log2FoldChange),"missing fold change",default="eligible")]
genes[,mb:=(start+end)%/%2L%/%1000000L]
print(genes[, .N,by=reason])
eligible <- genes[reason=="eligible",.(gene_id,gene_symbol,chrom,start,end,mb,baseMean,log2FoldChange,padj)]
eligible[,len:=end-start]
stopifnot(all(eligible$len>0))
eligible[,c("loglen","logbm"):=list(log10(len),log2(baseMean+1))]
absent <- eligible[!ub,on=c("chrom","mb")]
print(head(absent))
fwrite(genes[reason!="eligible",.(gene_id,reason)],file.path(out,"excluded_genes.tsv.gz"),sep="\t")
write_precise(absent,file.path(out,"unmatched_megabases.tsv.gz"))
all_genes <- merge(eligible,ub,by=c("chrom","mb"))
stopifnot(nrow(eligible)==nrow(all_genes)+nrow(absent))

# 26i.2  Keep right-closed empirical quantile groups for tied values ----
# The historical field called frac_down_sig counted every adjusted
# P below .05, regardless of sign. Report that under its actual meaning,
# then require negative or positive effects for the directional fractions.
# A missing adjusted P cannot count as a discovery and stays in the base.
quantile_group <- function(x,n) {
  breaks <- quantile(x,(0:n)/n,type=7,names=FALSE)
  stopifnot(!anyDuplicated(breaks))
  cut(x,breaks,include.lowest=TRUE,right=TRUE,labels=FALSE)-1L
}
all_genes[,expr_q:=quantile_group(logbm,4)]
all_genes[,len_q:=quantile_group(loglen,4)]
all_genes[,map_q:=quantile_group(ub_map,5)]
all_genes[,significant:=is.finite(padj) & padj<threshold]
quintiles <- all_genes[,.(n=.N,mean_lfc=mean(log2FoldChange),frac_significant=mean(significant),
      median_len_kb=median(len)/1000,map=mean(ub_map),frac_down=mean(significant & log2FoldChange<0),
      frac_up=mean(significant & log2FoldChange>0),n_missing_adj=sum(!is.finite(padj)),
      n_any=sum(significant),n_down=sum(significant & log2FoldChange<0),n_up=sum(significant & log2FoldChange>0)),
      by=map_q][order(map_q)]
quintiles[,historical_overcount:=n_any-n_down]
print(quintiles)
write_precise(quintiles,file.path(out,"map_rna_quintiles.tsv"))
rho <- rbindlist(lapply(c("expr_q","len_q","overall"),function(field) {
  group <- if (field=="overall") rep(0,nrow(all_genes)) else all_genes[[field]]
  all_genes[,.(stratum=field,n=.N,rho=cor(ub_map,log2FoldChange,method="spearman")),by=.(group=group)]
}))
print(rho)
write_precise(rho,file.path(out,"rank_correlations.tsv"))
write_precise(all_genes,file.path(out,"quintile_membership.tsv.gz"))

# 26i.3  Distinguish regional peak counts from a gene's own overlap ----
# A BED interval [s,e) touches [left,right) only when s<right and e>left.
# The original left-edge search retained e==left. Repeat and count the
# boundary coincidences separately, retaining every changed gene.
peak_density <- function(bed) bed[,.(n=.N),by=.(chrom,mb=(start+end)%/%2L%/%1000000L)]
ac_counts <- setnames(peak_density(ac),"n","n_ac")
ub_counts <- setnames(peak_density(up),"n","n_ubup")
gene_data <- merge(eligible,pc,by=c("chrom","mb"),all.x=TRUE)
gene_data <- merge(gene_data,ac_counts,by=c("chrom","mb"),all.x=TRUE)
gene_data <- merge(gene_data,ub_counts,by=c("chrom","mb"),all.x=TRUE)
gene_data[is.na(n_ac),n_ac:=0L]
gene_data[is.na(n_ubup),n_ubup:=0L]
gene_data[,c("own_reported","own_half_open"):={
  calls <- up[chrom==.BY$chrom][order(start)]
  stopifnot(!is.unsorted(calls$end))
  hi <- findInterval(end+flank,calls$start,left.open=TRUE)
  historical <- hi-findInterval(start-flank,calls$end,left.open=TRUE)
  corrected <- hi-findInterval(start-flank,calls$end)
  list(pmax(0L,historical),pmax(0L,corrected))
},by=chrom]
print(gene_data[own_reported!=own_half_open,.(gene_id,gene_symbol,chrom,start,end,own_reported,own_half_open)])
write_precise(gene_data,file.path(out,"gene_covariates.tsv.gz"))

# 26i.4  Use a chromosome block for uncertainty ----
# Each score vector is summed over all genes on one chromosome. Use the
# original finite-sample correction and normal critical value. These are
# associations. The ub gain covariates come from the same mutant contrast.
cluster_fit <- function(formula,d) {
  model <- lm(formula,data=d,na.action=na.fail)
  design <- model.matrix(model)
  names <- colnames(design)
  n <- nrow(design)
  p <- ncol(design)
  stopifnot(model$rank==p)
  bread <- solve(crossprod(design))
  scores <- rowsum(design*residuals(model),d$chrom)
  g <- nrow(scores)
  correction <- g/(g-1)*(n-1)/(n-p)
  covariance <- correction*bread%*%crossprod(scores)%*%bread
  beta <- coef(model)
  se <- sqrt(diag(covariance))
  z <- beta/se
  output <- data.table(term=names,n=n,chromosomes=g,estimate=unname(beta),se=unname(se),
       statistic=unname(z),p=2*pnorm(-abs(z)),lo=beta-qnorm(.975)*se,hi=beta+qnorm(.975)*se)
  list(result=output,formula=formula,genes=d$gene_id,clusters=d$chrom,
       terms=names,rank=p,correction=correction,scores=scores,covariance=covariance)
}
initial <- cluster_fit(log2FoldChange~ub_map+loglen+logbm,all_genes)
print(initial$result)
basic <- log2FoldChange~ub_map+loglen+logbm
neighborhood <- update(basic,.~.+log1p(n_ac)+log1p(n_ubup))
compartment <- update(neighborhood,.~.+adult_ctrl+adult_change)
own <- update(compartment,.~.+own_any)
full <- update(own,.~.+factor(chrom))
region_only <- update(compartment,.~.+factor(chrom))
models <- list(basic=basic,neighborhood=neighborhood,compartment=compartment,own=own,full=full)
maps <- list(all=ub,inter=regions[cls=="inter",.(chrom,mb,ub_map=lr)],
             genic=regions[cls=="genic",.(chrom,mb,ub_map=lr)])

# 26i.5  Change the quiet map and omit genes near any ub gain peak ----
# Use a separate many-to-one join for each definition. Its 200 kb
# requirement changes which genes can enter, especially for genic tiles.
estimates <- fits <- list()
for (k in names(maps)) {
  d <- merge(gene_data,maps[[k]],by=c("chrom","mb"))
  d <- d[is.finite(adult_ctrl) & is.finite(ub_map)]
  stopifnot(!anyDuplicated(d$gene_id),all(is.finite(d$adult_change)))
  for (rule in c("reported","half_open")) {
    d[,own_any:=as.integer(get(paste0("own_",rule))>0L)]
    options <- if (k=="all") models else list(basic=basic,region=region_only,full=full)
    options$no_local <- if(k=="all") compartment else region_only
    for (label in names(options)) {
      selected <- if(label=="no_local") d[own_any==0L] else d
      fit <- cluster_fit(options[[label]],selected)
      id <- paste(k,rule,label)
      fits[[id]] <- fit
      slope <- fit$result[term=="ub_map"]
      estimates[[id]] <- cbind(map=k,rule=rule,model=label,slope,
          own_any_coef=if("own_any" %in% fit$terms) fit$result[term=="own_any",estimate] else NA_real_)
    }
  }
}
result <- rbindlist(estimates)
print(result[rule=="reported",.(map,model,n,estimate,se,own_any_coef)])
write_precise(result,file.path(out,"clustered_slopes.tsv"))
saveRDS(c(list(initial=initial),fits),file.path(out,"clustered_models.rds"))
cat("Saved model membership, chromosome scores, intervals and estimates in",out,"\n")
