# 65_methylation_context/section_65m03_pool_models.R
# How many regions differ when the eight adult pools supply the replication?
# Unit    One tested annotation row, split by chromosome set and mark.
# Inputs  65m01 sample order and the six 65m02 classified count tables.
# Outputs 65_methylation_context/tables/{pool_models,sex_models,paired_diagnostics}.rds
#         and sex_calibration.tsv, model_support.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m03_pool_models.R

suppressPackageStartupMessages({library(edgeR);library(limma);library(dplyr)})
source("65_methylation_context/context_models.R")
meta <- read_meta()
rownames(meta) <- meta$release_order
ids <- meta$sample_id
design <- pool_designs(meta,adjust_batch=TRUE)$genotype
rownames(design) <- rownames(meta)
orthogonal <- pool_contrasts(meta)
targets <- c("mc","hmc","modc")

# 1. Follow the classified mCG counts in one gene. One column per
# pool gives the control and mutant means. Only the paired model
# uses two adjacent columns per pool, with successes and failures.
genes <- region_counts("genes")
gene <- genes[genes$name=="Lypla1" & !is.na(genes$name),]
i <- 1L
control <- meta$condition=="control"
print(gene[i,c(keys,"name","mc_delta")])
print(data.frame(meta,mc=as.numeric(pool_matrix(gene,"mc",ids)[i,]),
                      depth=as.numeric(pool_matrix(gene,"n",ids)[i,])))
print(design)
print(edgeR::modelMatrixMeth(design))

# 2. Use only rows with a measured fraction in every pool. Keep X
# separate and set aside Y for the direct coverage analysis. T includes
# untyped modified calls, so the first two fractions need not sum to it.
tests <- diagnostics <- support <- sex_models <- sex_summary <- list()
for (ctx in c("genes","promoters","tss","cgi","shores","shelves")) {
  rows <- region_counts(ctx)
  for (group in c("auto","X")) {
    where <- if (group=="auto") rows$Chromosome %in% autosomes else rows$Chromosome=="X"
    d <- rows[where,]
    measured <- rowSums(pool_matrix(d,"n",ids)==0)==0
    unavailable <- d[!measured,c("row",keys)]
    if (nrow(unavailable)) print(head(unavailable))
    d <- d[measured,]
    depth <- pool_matrix(d,"n",ids)
    for (mark in targets) {
      count <- pool_matrix(d,mark,ids)
      fraction <- count/depth
      ctrl <- 100*rowMeans(fraction[,control])
      delta <- 100*(rowMeans(fraction[,!control])-rowMeans(fraction[,control]))
      label <- paste(ctx,group,mark,sep="_")
      base <- data.frame(context=ctx,chrom_class=group,row=d$row,mark,
                         delta_pp=delta,ctrl_pct=ctrl,sites=d$new_sites,N=rowSums(depth))

      # 3. edgeR returns a log2 odds change. Limma uses either a
      # transformed fraction or percentage points. The latter slope
      # must equal the simple contrast in this balanced design.
      paired <- paired_context(count,depth,design)
      diagnostics[[label]] <- paired$diagnostics
      angle <- asin(sqrt(fraction))
      angular <- moderate_context(angle,design,d$new_sites)
      percent <- moderate_context(100*fraction,design,d$new_sites)
      fits <- list(edgeR=paired$tests,asin=moderated_term(angular,"gt"),
                   percent=moderated_term(percent,"gt"))
      stopifnot(max(abs(fits$percent$beta-delta),na.rm=TRUE)<1e-7)
      for (method in names(fits)) {
        fit <- fits[[method]]
        id <- paste(label,method,sep="_")
        tests[[id]] <- data.frame(base,method,fit[c("beta","p","q","s2post","df")])
        support[[id]] <- data.frame(context=ctx,chrom_class=group,mark,method,
          eligible=sum(measured),absent=sum(!measured),fit=sum(is.finite(fit$beta)),
          up=sum(fit$q<.05 & fit$beta>0),down=sum(fit$q<.05 & fit$beta<0))
      }
      cat(label,nrow(d),"tested, edgeR / angular / percent calls",
          vapply(fits,function(x) sum(x$q<.05),numeric(1)),"\n")

      # 4. Sex calibration uses the same interaction as an additional
      # predictor and as the comparison term. Keep all p values to see
      # the unadjusted and the BH threshold separately.
      if (mark=="modc") next
      for (other in interactions) {
        name <- paste(label,other,sep="_")
        result <- sex_check(angle,d$new_sites,orthogonal,other)
        sex_summary[[name]] <- data.frame(context=ctx,chrom_class=group,mark,other,result$report)
        sex_models[[name]] <- list(row=d$row,design=result$design,rows=result$rows,
                                   sex=result$sex,interaction=result$interaction)
      }
    }
  }
}
all_models <- bind_rows(tests)
print(bind_rows(support) %>% filter(chrom_class=="auto",mark=="mc"))
saveRDS(all_models,file.path(tables,"pool_models.rds"))
saveRDS(sex_models,file.path(tables,"sex_models.rds"))
saveRDS(diagnostics,file.path(tables,"paired_diagnostics.rds"))
write_precise(bind_rows(support),file.path(tables,"model_support.tsv"))
write_precise(bind_rows(sex_summary),file.path(tables,"sex_calibration.tsv"))
cat("Saved",nrow(all_models),"model records and",length(sex_models),"sex calibrations in",tables,"\n")
