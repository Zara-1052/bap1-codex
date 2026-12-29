# 65_gst_young/section_65gy09_aligned_interactions.R
# Do paired-end counts support an age-by-genotype interaction on adult windows?
# Unit    One autosomal August window with a genotype effect in each collection.
# Inputs  65gy04 paired counts and library totals, 65gy05 contrast definitions.
# Outputs 65_gst_young/tables/ fc_interactions.tsv, fc_dispersion.tsv, fc_fits/*.rds.
# From research/R in R_env run
# Rscript 65_gst_young/section_65gy09_aligned_interactions.R

suppressPackageStartupMessages({library(DESeq2);library(edgeR)})
source("65_gst_runs/input_tables.R")
source("65_gst_young/count_models.R")
source("65_gst_young/interaction_design.R")
d <- read_gst("fc_libraries.tsv",young_tables)
m <- read_gst("fc_counts.rds",young_tables)
x <- m$adult
stopifnot(identical(d$lib,colnames(x)),nrow(x)==nrow(m$regions))
folder <- file.path(young_tables,"fc_fits")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
reported <- m$regions$FDR<threshold
up <- reported & m$regions$Fold>0
summary_calls <- function(label,q,lfc,index) {
  selected <- !is.na(q) & q<threshold
  lab <- reported[index]
  stopifnot(length(q)==length(lab),length(q)==length(lfc))
  data.frame(test=label,n_tested=length(q),calls=sum(selected),pos=sum(selected & lfc>0),
       neg=sum(selected & lfc<0),min_padj=min(q,na.rm=TRUE),
       shared_with_lab=sum(selected & lab),lab_calls=sum(lab))
}

# 1. Ten September adults and ten P13 libraries have equal
# replication. Here a positive coefficient means a larger mutant
# effect in P13. It reverses the sign of the September-minus-P13
# comparison in the 30-library model below.
ad <- which(d$grp=="a250917")
young <- which(d$grp=="P13")
i <- c(ad,young)
meta <- data.frame(row.names=d$lib[i],cond=factor(d$genotype[i],levels=c("ctrl","mut")),
                  age=factor(d$stage[i],levels=c("adult","P13")))
formula <- ~age+cond+age:cond
design <- model.matrix(formula,meta)
print(design)
keep <- rowSums(x[,i])>0
dds <- DESeqDataSetFromMatrix(x[keep,i],meta,formula)
sizeFactors(dds) <- d$tot_autX[i]/mean(d$tot_autX[i])
dds <- estimateDispersions(dds,fitType="local",quiet=TRUE)
dds <- nbinomWaldTest(dds,quiet=TRUE)
result <- results(dds,name="ageP13.condmut")
saveRDS(list(table=as.data.frame(result),design=design,depth=sizeFactors(dds),
            dispersion=dispersions(dds),keep=keep),file.path(folder,"interaction20_DESeq2.rds"))
reports <- list()
reports$wald <- summary_calls("interaction P13 minus adult250917 (DESeq2 Wald; pos/neg are P13 minus adult)",
                           result$padj,result$log2FoldChange,keep)
print(reports$wald)

# 2. Both 20-sample edgeR analyses use the rows retained by the
# initial full-library filter. This TMM variant estimates factors
# after filtering, unlike the TMM variant in the 30-library test.
full <- DGEList(x[,i],lib.size=d$tot_autX[i])
expressed <- filterByExpr(full,design=design)
for (method in c("lib","TMM")) {
  y <- if (method=="lib") full[expressed,,keep.lib.sizes=TRUE] else
                          calcNormFactors(DGEList(x[expressed,i]),method="TMM")
  y <- estimateDisp(y,design)
  fit <- glmQLFit(y,design,robust=TRUE)
  test <- glmQLFTest(fit,coef="ageP13:condmut")
  r <- topTags(test,n=Inf,sort.by="none")$table
  saveRDS(list(table=r,design=design,size=y$samples,keep=expressed,common=y$common.dispersion,
               dispersion=y$tagwise.dispersion,df=fit$df.prior),file.path(folder,paste0("interaction20_",method,".rds")))
  label <- sprintf("interaction P13 minus adult250917 (20-lib edgeR QL, %s; pos/neg are P13 minus adult)",method)
  reports[[method]] <- summary_calls(label,r$FDR,r$logFC,expressed)
}

# 3. Compare adult minus young directly using all 30 libraries.
# The second contrast compares adults and P12 in the same run.
# It has a single adult library per genotype and shares dispersion
# estimates with the other collections.
joint <- interaction_design(d$grp,d$genotype,d$lib)
tests <- joint$tests[c("a250917_minus_P13","a260404_minus_P12")]
for (method in c("lib","TMM")) {
  fit <- region_ql(x,d$tot_autX,joint$design,method,contrasts=tests)
  saveRDS(fit,file.path(folder,paste0("interaction30_",method,".rds")))
  for (comparison in names(tests)) {
    r <- fit$tables[[comparison]]
    label <- sprintf("30-lib edgeR QL %s (%s), adult minus young",comparison,method)
    reports[[label]] <- summary_calls(label,r$FDR,r$logFC,fit$keep)
  }
}
out <- do.call(rbind,reports)
print(out,row.names=FALSE)
write_precise(out,file.path(young_tables,"fc_interactions.tsv"))

# 4. Could age-specific dispersion explain the difference in power?
# Estimate it afresh in each run for all windows and for the adult
# gains only. Conditioning on adult changes can affect this diagnostic.
spread <- list()
for (label in c("P13","a250917")) {
  use <- which(d$grp==label)
  single <- model.matrix(~factor(d$genotype[use]))
  for (set in c("all","lab_up")) {
    rows <- if (set=="all") rep(TRUE,nrow(x)) else up
    y <- DGEList(x[rows,use],lib.size=d$tot_autX[use])
    keep <- filterByExpr(y,design=single)
    y <- estimateDisp(y[keep,,keep.lib.sizes=TRUE],single)
    spread[[paste(label,set)]] <- data.frame(run=label,set,n_rows=nrow(y),common_dispersion=y$common.dispersion)
  }
}
print(do.call(rbind,spread))
write_precise(do.call(rbind,spread),file.path(young_tables,"fc_dispersion.tsv"))
cat("Saved the two interaction designs and dispersion diagnostics in",young_tables,"\n")
