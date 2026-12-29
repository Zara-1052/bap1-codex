# 19_long_genes/section_19n_relative_rna.R
# Does the intron-to-junction RNA ratio change with the DNA response?
# Unit    One long gene measured on both RNA features, then one RNA library
# Inputs  19m components, laboratory RNA contrasts and 19b DNA baselines
# Outputs 19_long_genes/tables/relative_{effects,libraries,eligibility}.tsv.gz
# From research/R in cleave run   Rscript 19_long_genes/section_19n_relative_rna.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/assays.R")
source("19_long_genes/component_statistics.R")
out <- "19_long_genes/tables"
genes <- readRDS(file.path(out,"component_genes_unrounded.rds"))
inputs <- readRDS(file.path(out,"component_inputs.rds"))
lab <- inputs$metadata
ctrl <- lab$condition == "ctrl"
metrics <- c(rna_sources,paste0("intron_minus_",rna_sources[-1]))
conditions <- data.frame(kind = c("main","main","main","all_positive","offset2","common_splice","plain","no_blacklist"),
                         cut = c(10,25,50,10,10,10,10,10),offset = c(.5,.5,.5,0,2,.5,.5,.5))

# 19n.1  Construct independent baseline controls for the DNA sensitivity
# Batch one responses use controls from batch two for the adjustment,
# and conversely. The two sexes are averaged within each control batch.
intervals <- read_long(file.path(out,"intervals.tsv.gz"))
dna <- intervals[match(genes$gid,intervals$gid), ]
covariates <- list(none = character(),geometry = basic[1:4],external = c(basic[1:4],external),
                   abundance = c(basic,external),state = c(basic,external,extra))
phenotype <- as.data.frame(lapply(inputs$response[targets],rowMeans))
measurements <- setNames(rep(list(phenotype),length(covariates)),names(covariates))
for (batch in 1:2) {
  other <- 3L-batch
  suffix <- if (other == 1L) "" else "-B2"
  prefix <- paste0("C",other,"_")
  for (key in c("mc","hmc")) {
    columns <- paste0("evoC-Bap1-ctrl-",c("F","M"),suffix,"_",key)
    genes[[paste0(prefix,key)]] <- 100*rowMeans(dna[columns])
    genes[[paste0(prefix,key,"2")]] <- genes[[paste0(prefix,key)]]^2
  }
  genes[[paste0(prefix,"both")]] <- genes[[paste0(prefix,"mc")]]*genes[[paste0(prefix,"hmc")]]
  name <- paste0("B",batch,"_hold")
  covariates[[name]] <- c(basic[1:4],external,grep(paste0("^",prefix),names(genes),value = TRUE))
  measurements[[name]] <- as.data.frame(lapply(inputs$response[c("share","total")],function(x) rowMeans(x[,c(batch,batch+2)])))
}

# 19n.2  Use the same pseudocount convention for every count-based feature
# This is a different question from comparing the correlations of two
# assays. An individual library now supplies one log2 intron / splice ratio
# per gene. Subtract identical depth terms only after adding the prior.
rna_values <- function(keys,offset) {
  arm <- lapply(keys,function(key) {
    x <- inputs$raw[[key]]
    if (offset == 0) x[x <= 0] <- NA_real_
    value <- log2(x+offset)
    if (key != "salmon") value <- sweep(value,2,log2(inputs$size),"-")
    value
  })
  relative <- lapply(arm[-1],function(x) arm[[1]]-x)
  do.call(cbind,c(arm,relative))
}
# Each row of the returned matrices corresponds to one DNA or chromatin
# predictor. Each column in a metric corresponds to a physical RNA library.
slopes <- function(values,change,design,mask) {
  residual <- component_residuals(change[mask, ,drop = FALSE],design[mask, ,drop = FALSE])
  sd <- sqrt(colMeans(residual^2))
  stopifnot(all(sd > 0),all(is.finite(sd)))
  weights <- sweep(residual,2,sd*nrow(residual),"/")
  stopifnot(max(abs(colSums(weights))) < 1e-8)
  estimates <- crossprod(weights,values[mask, ,drop = FALSE])
  libraries <- lapply(seq_along(metrics),function(j) estimates[,(j-1L)*nrow(lab)+seq_len(nrow(lab)),drop = FALSE])
  names(libraries) <- metrics
  delta <- vapply(libraries,function(m) rowMeans(m[,!ctrl,drop = FALSE])-rowMeans(m[,ctrl,drop = FALSE]),
                  numeric(nrow(estimates)))
  stopifnot(max(abs(delta[,5:7]-(delta[,1]-delta[,2:4]))) < 1e-10)
  list(libraries = libraries,delta = delta,sd = sd)
}

# 19n.3  Separate age-adjusted library uncertainty from chromosome omissions
# Omit a chromosome and refit the projection at each step. Do not delete
# the corresponding RNA controls or condition on a particular RNA gene sign.
rows <- scores <- eligibility <- list()
for (i in seq_len(nrow(conditions))) {
  spec <- conditions[i, ]
  keys <- rna_sources
  if (spec$kind == "plain") keys[1] <- "plain"
  if (spec$kind == "common_splice") keys[2] <- "universal"
  eligible <- genes$panel == "other"
  for (key in keys) {
    counts <- inputs$raw[[key]]
    eligible <- eligible & complete.cases(counts) & rowMeans(counts) >= spec$cut
    if (spec$offset == 0) eligible <- eligible & rowSums(counts <= 0) == 0L
  }
  if (spec$kind == "no_blacklist") eligible <- eligible & !genes$artifact
  values <- rna_values(keys,spec$offset)
  include <- if (spec$kind == "main" && spec$cut == 10) names(covariates) else c("none","external","abundance")
  for (control in include) {
    features <- covariates[[control]]
    design <- as.matrix(genes[features])
    change <- as.matrix(measurements[[control]])
    keep <- eligible
    if (length(features)) keep <- keep & complete.cases(design)
    stopifnot(all(is.finite(values[keep, ])),all(is.finite(change[keep, ])))
    eligibility[[length(eligibility)+1L]] <- data.frame(spec,control,gid = genes$gid,eligible,keep,row.names = NULL)
    full <- slopes(values,change,design,keep)
    omitted <- vapply(autosomes,function(chr) {
      as.vector(slopes(values,change,design,keep & genes$chrom != chr)$delta)
    },numeric(length(full$delta)))
    width <- matrix(qt(.975,18)*sqrt(18*rowMeans((omitted-rowMeans(omitted))^2)),nrow = ncol(change))
    for (j in seq_len(ncol(change))) for (k in seq_along(metrics)) {
      score <- full$libraries[[k]][j, ]
      a <- assay(metrics[k],"adult","adult","log2",lab$public_name,!ctrl,
                 category_matrix(lab$age_days),matrix(score,nrow = 1))
      fit <- estimate_score(a,score)
      stopifnot(fit$df == 8L,abs(fit$estimate-full$delta[j,k]) < 1e-10)
      pairs <- score[!ctrl]-score[ctrl]
      header <- data.frame(spec,control,target = colnames(change)[j],metric = metrics[k])
      rows[[length(rows)+1L]] <- data.frame(header,n = sum(keep),sd = unname(full$sd[j]),delta = fit$estimate,
         lo = fit$lo,hi = fit$hi,genomic_lo = full$delta[j,k]-width[j,k],genomic_hi = full$delta[j,k]+width[j,k],
         min_pair = min(pairs),max_pair = max(pairs),n_pos = sum(pairs > 0),row.names = NULL)
      scores[[length(scores)+1L]] <- data.frame(header,sample = lab$public_name,score = unname(score),row.names = NULL)
    }
  }
  cat(spec$kind,spec$cut,spec$offset,sum(eligible),"eligible genes\n")
}
effects <- bind_rows(rows)
print(filter(effects,target == "share",metric == "intron_minus_junction",kind == "main",cut == 10))
write_long(effects,file.path(out,"relative_effects.tsv.gz"),digits = 12L)
write_long(bind_rows(scores),file.path(out,"relative_libraries.tsv.gz"),digits = 12L)
write_long(bind_rows(eligibility),file.path(out,"relative_eligibility.tsv.gz"))
