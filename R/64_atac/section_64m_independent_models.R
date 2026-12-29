# 64_atac/section_64m_independent_models.R
# Do the pair-count effects persist with edgeR quasi-likelihood and held-out collections?
# Unit    One tested full peak, with the collection represented in the design or used for validation.
# Inputs  64g alignment matrices, 64a index sizes and 64l DESeq2 fits on the same counts.
# Outputs 64_atac/read_models/<coordinates>/ edgeR fits, normalization.tsv, v6_de_summary.tsv,
#         v6_heldout_dates.tsv and v6_deseq2_reads_all.tsv.gz.
# From research/R in R_env run   Rscript 64_atac/section_64m_independent_models.R

suppressPackageStartupMessages(library(edgeR))
source("shared/precision.R")
folder <- "64_atac/tables"
definition <- Sys.getenv("ATAC_COORDINATES","reported")
stopifnot(definition %in% c("reported","bed"))
out <- file.path("64_atac/read_models",definition)
samples <- read.delim(file.path(folder,"libraries.tsv"))
index <- read.delim(file.path(folder,"idxstats_mapped.tsv"))
lab <- readRDS(file.path(folder,"reports.rds"))$full
matrices <- readRDS(file.path(folder,"alignment_matrices.rds"))
data.table::setDTthreads(1L)
set.seed(20261219L)
geno <- factor(samples$genotype,levels=c("ctrl","mut"))
date <- factor(samples$date)
L <- index$mapped
Fr <- if (definition=="reported") matrices$frags else matrices$bed_frags
stopifnot(identical(index$library,samples$library),identical(index$library,colnames(Fr)),
          identical(rownames(Fr),paste0("r",lab$rid)))
auto <- !lab$Peak_Chr %in% c("chrX","chrY")
M <- Fr[auto,]

# 1. The library denominator includes all mapped reads. Here TMM
# and RLE are edgeR factors relative to that denominator, estimated
# from the autosomal peaks. A value of one leaves the size unchanged.
base <- edgeR::DGEList(M,lib.size=L)
factors <- list("library size"=rep(1,ncol(M)),
  "TMM on peak counts"=edgeR::calcNormFactors(base,method="TMM")$samples$norm.factors,
  "RLE on peak counts"=edgeR::calcNormFactors(base,method="RLE")$samples$norm.factors)
scaling <- data.frame(library=samples$library,date,geno,lib_mapped=L,nf_TMM=factors[[2]],nf_RLE=factors[[3]])
print(scaling)
write_precise(scaling,file.path(out,"normalization.tsv"))

# 2. Estimate negative binomial dispersion and quasi-likelihood uncertainty.
# Each tested coefficient is the mutant-control change, last in
# the design. Save full estimates, sample offsets and row order.
quasi <- function(y,design) {
  fit <- edgeR::glmQLFit(edgeR::estimateDisp(y,design),design)
  test <- edgeR::glmQLFTest(fit,coef=ncol(design))
  values <- edgeR::topTags(test,n=Inf,sort.by="none")$table
  list(engine="edgeR",values=values,factors=test$samples,dispersion=test$dispersion,
       rows=rownames(test),design=test$design)
}
record <- function(tag,scale,design,lfc,significant) {
  up <- sum(significant & lfc>0)
  down <- sum(significant & lfc<0)
  large <- lfc>1
  negative <- lfc< -1
  # The first summaries left median and large-effect counts missing
  # if even one effect was undefined. Preserve that behavior and
  # calculate the finite-row summaries below.
  data.frame(test=tag,scale,design,N=length(lfc),sig=sum(significant),up,down,
    up_share=up/(up+down),median_lfc=median(lfc),big_up_lfc_gt1=sum(large),
    big_down_lfc_lt_m1=sum(negative),big_up_share=sum(large)/(sum(large)+sum(negative)),
    sig_big_up=sum(significant & large),sig_big_down=sum(significant & negative),
    finite=sum(is.finite(lfc)),finite_median=median(lfc,na.rm=TRUE),
    finite_gain=sum(large,na.rm=TRUE),finite_loss=sum(negative,na.rm=TRUE))
}
designs <- list("~genotype"=model.matrix(~geno),"~date+genotype"=model.matrix(~date+geno))
summary <- list()
for (i in seq_along(factors)) for (j in seq_along(designs)) {
  y <- edgeR::DGEList(M,lib.size=L,norm.factors=factors[[i]])
  fitted <- quasi(y,designs[[j]])
  tag <- paste0("quasi_",i,"_",j)
  saveRDS(fitted,file.path(out,paste0(tag,".rds")))
  d <- fitted$values
  summary[[tag]] <- record("edgeR_QL_frags_autosomal",names(factors)[i],names(designs)[j],
                           d$logFC,d$FDR<.05)
  print(summary[[tag]][c("scale","design","up","down")])
}

# 3. Re-estimate TMM within each date. Test under the library and
# within-date composition scales separately, using different animals
# on each side of the replication question.
by_date <- list()
for (day in levels(date)) for (scale in c("library size","TMM")) {
  keep <- date==day
  g <- droplevels(geno[keep])
  y <- edgeR::DGEList(M[,keep],lib.size=L[keep])
  if (scale=="TMM") y <- edgeR::calcNormFactors(y,method="TMM")
  fit <- quasi(y,model.matrix(~g))
  tag <- paste("validation",day,scale,sep="_")
  saveRDS(fit,file.path(out,paste0(tag,".rds")))
  d <- fit$values
  by_date[[paste(day,scale)]] <- d
  summary[[tag]] <- record(paste0("edgeR_QL_frags_date",day),scale,"~genotype (3 v 3)",d$logFC,d$FDR<.05)
}
holdout <- list()
for (scale in c("library size","TMM")) for (from in levels(date)) {
  to <- setdiff(levels(date),from)
  a <- by_date[[paste(from,scale)]]
  b <- by_date[[paste(to,scale)]]
  stopifnot(identical(rownames(a),rownames(b)))
  selection <- list(up=a$FDR<.05 & a$logFC>0,down=a$FDR<.05 & a$logFC<0,
                    "reference: FDR>=0.5, fraction positive"=a$FDR>=.5)
  for (direction in names(selection)) {
    use <- selection[[direction]]
    agrees <- if (direction=="down") b$logFC[use]<0 else b$logFC[use]>0
    holdout[[paste(scale,from,direction)]] <- data.frame(scale,select_date=from,score_date=to,
      direction,n=sum(use),same_sign=mean(agrees))
  }
}
held <- do.call(rbind,holdout)
print(held)
write_precise(held,file.path(out,"v6_heldout_dates.tsv"))

# 4. Join the four DESeq2 summaries on identical test populations
# from 64l. Keep their original unrounded probabilities and effects.
negative_binomial <- list()
for (scope in c("all","autosomal")) for (unit in c("reads","frags")) {
  tag <- paste(unit,scope,sep="_")
  fit <- readRDS(file.path(out,paste0("idxstats_mapped_",tag,".rds")))
  d <- fit$values
  keep <- !is.na(d$padj) & d$padj<.05
  negative_binomial[[tag]] <- record(paste0("DESeq2_",tag),"library size (idxstats mapped)",
                                   "~genotype",d$log2FoldChange,keep)
  if (tag=="reads_all") write_precise(data.frame(rid=fit$rows,lfc=d$log2FoldChange,padj=d$padj),
                                     file.path(out,"v6_deseq2_reads_all.tsv.gz"))
}
all <- do.call(rbind,c(negative_binomial,summary))
write_precise(all,file.path(out,"v6_de_summary.tsv"))
cat("Saved independent estimates, scales and both held-out directions in",out,"\n")
