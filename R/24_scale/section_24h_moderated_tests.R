# 24_scale/section_24h_moderated_tests.R
# Which region calls depend on depth or on adjustment for collection date?
# Unit: one distinct region in a six-control versus six-mutant comparison.
# Inputs: 24g unfiltered matrices and the 24e1 sample registry.
# Outputs: tables/regions/limma.tsv, per-region model tables and changes
# in signs and BH calls when replacing fragment counts by readable coverage.
# Working directory: research/R
# Rscript 24_scale/section_24h_moderated_tests.R

library(data.table)
setDTthreads(1L)
suppressPackageStartupMessages(library(limma))
source("shared/precision.R")
out <- "24_scale/tables/regions"
matrices <- readRDS(file.path(out,"matrices.rds"))
libraries <- fread("24_scale/tables/trace/version_hashes.tsv",colClasses=list(character="date"))
libs <- libraries$lib
geno <- factor(libraries$genotype,levels=c("ctrl","mut"))
date <- factor(libraries$date)
threshold <- .05
designs <- list(genotype=model.matrix(~geno),"date+genotype"=model.matrix(~date+geno))
for (name in names(designs)) rownames(designs[[name]]) <- libs
print(designs[["date+genotype"]])
saveRDS(designs,file.path(out,"designs.rds"))
cat("limma",as.character(packageVersion("limma")),"\n")

# 24h.1  Follow the late H3K27me3 regions on the corrected share scale ----
# A region silent in every sample gives no evidence about a contrast.
# Compute the fifth percentile over positive cells of this region set
# and scale. The shared offset also permits a region silent in one group.
# This models the available signal matrices. The exact original lab
# notebook and its input regions are unknown.
late <- matrices$me3late$share_q30u
x <- as.matrix(late[,..libs])
nonzero <- rowSums(x)>0
offset <- quantile(x[x>0],.05,names=FALSE)
y <- log2(x[nonzero,,drop=FALSE]+offset)
fit <- limma::eBayes(limma::lmFit(y,designs$genotype),trend=TRUE)
tests <- limma::topTable(fit,coef="genomut",number=Inf,sort.by="none",adjust.method="BH")
print(head(cbind(late[nonzero,.(chrom,start,end)],tests)))
cat(nrow(late)-nrow(tests),"regions all zero, offset",offset,"\n")

# 24h.2  Refit for the other scales and the paired-date model ----
# Each region set, scale and design is a separate testing family. BH is
# applied across all nonzero rows of that family. Preserve the input index
# so that changed calls can be traced back to one library's measurements.
fit_regions <- function(d,design) {
  x <- as.matrix(d[,..libs])
  stopifnot(identical(colnames(x),rownames(design)))
  include <- rowSums(x)>0
  off <- quantile(x[x>0],.05,names=FALSE)
  y <- log2(x[include,,drop=FALSE]+off)
  fit <- limma::eBayes(limma::lmFit(y,design),trend=TRUE)
  test <- limma::topTable(fit,coef="genomut",number=Inf,sort.by="none",adjust.method="BH")
  hits <- cbind(d[include,.(chrom,start,end)],index=which(include),as.data.table(test))
  hits[,call:=fcase(adj.P.Val<threshold & logFC>0,"up",
                    adj.P.Val<threshold & logFC<0,"down",default="none")]
  report <- hits[,.(offset=off,n=.N,median_logFC=median(logFC),mean_logFC=mean(logFC),
                    frac_neg=mean(logFC<0),sig_up=sum(call=="up"),sig_down=sum(call=="down"))]
  list(report=report,estimates=hits)
}
summaries <- changes <- list()
for (s in names(matrices)) {
  estimates <- list()
  for (scale in c("share_all","share_q30u","rnorm","midpoint_readable","depth_all","depth_q30u")) {
    for (spec in names(designs)) {
      outcome <- fit_regions(matrices[[s]][[scale]],designs[[spec]])
      id <- paste(s,scale,spec)
      summaries[[id]] <- cbind(set=s,scale=scale,design=spec,outcome$report)
      estimates[[paste(scale,spec)]] <- outcome$estimates
    }
  }
  saveRDS(estimates,file.path(out,paste0("limma_",s,".rds")))
  for (kind in c("all","q30u")) {
    for (spec in names(designs)) {
      old <- estimates[[paste(paste0("depth_",kind),spec)]]
      new <- estimates[[paste(paste0("share_",kind),spec)]]
      stopifnot(identical(old$index,new$index))
      changes[[paste(s,kind,spec)]] <- data.table(set=s,frag=kind,design=spec,
        n=nrow(old),changed_direction=sum(sign(old$logFC)!=sign(new$logFC)),
        changed_BH=sum((old$adj.P.Val<threshold)!=(new$adj.P.Val<threshold)),
        changed_call=sum(old$call!=new$call),up_before=sum(old$call=="up"),up_after=sum(new$call=="up"),
        down_before=sum(old$call=="down"),down_after=sum(new$call=="down"),
        median_change=median(new$logFC-old$logFC),
        max_abs_effect_change=max(abs(new$logFC-old$logFC)))
    }
  }
  cat("Saved per-region estimates for",s,"\n")
}
report <- rbindlist(summaries)
adjusted <- rbindlist(changes)
print(adjusted[frag=="q30u" & design=="genotype"])
write_precise(report,file.path(out,"limma.tsv"))
write_precise(adjusted,file.path(out,"limma_changes.tsv"))
cat("Saved estimates, model summaries and changed calls in",out,"\n")
