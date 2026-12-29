# 25_ring1b/peak_models.R
# The package fits the negative-binomial GLM, dispersion trend, Wald
# test, independent filtering and BH adjustment. Keep the selected
# samples, offsets and contrast visible for every model.
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})
setDTthreads(1L)
source("shared/precision.R")

# With no external spike, library size and the median peak ratio are
# two relative reference scales. RLE uses only peaks observed in every
# selected library. The log median makes the convention for ties explicit.
relative_factors <- function(count,library_size,reference) {
  if (reference=="arithmetic") return(library_size/mean(library_size))
  if (reference=="geometric") return(library_size/exp(mean(log(library_size))))
  stopifnot(reference=="rle")
  keep <- rowSums(count>0L)==ncol(count)
  log_counts <- log(count[keep,,drop=FALSE])
  ratio <- log_counts-rowMeans(log_counts)
  exp(apply(ratio,2L,median))
}

# Historical labels "del" and "undel" are retained only as names
# for comparing pairs 3+4 versus 1+2. The read counts cannot establish
# their genotypes. The primary model uses the recorded condition.
study_designs <- function(libraries) {
  all <- rep(TRUE,nrow(libraries))
  genotype <- c("cond","mut","ctrl")
  list(
    "3rep_labelled"=list(take=libraries$primary,formula=~cond,contrast=genotype),
    "all8_labelled_prep"=list(take=all,formula=~prep+cond,contrast=genotype),
    "deleted_p3p4_paired"=list(take=libraries$pair %in% c("p3","p4"),formula=~pair+cond,contrast=genotype),
    "undeleted_p1p2_paired"=list(take=libraries$pair %in% c("p1","p2"),formula=~pair+cond,contrast=genotype),
    "p1p3_paired_mixed"=list(take=libraries$pair %in% c("p1","p3"),formula=~pair+cond,contrast=genotype),
    "p2p3_paired_mixed"=list(take=libraries$pair %in% c("p2","p3"),formula=~pair+cond,contrast=genotype),
    "all8_group_del_vs_ctrl"=list(take=all,formula=~prep+group,contrast=c("group","mutDel","ctrl")),
    "all8_group_undel_vs_ctrl"=list(take=all,formula=~prep+group,contrast=c("group","mutUndel","ctrl")),
    "all8_group_del_vs_undel"=list(take=all,formula=~prep+group,contrast=c("group","mutDel","mutUndel"))
  )
}

# Pair labels, conditions and preparation dates come directly from the
# 25w1 audit. Set factor levels after restricting to a model's sample set.
design_rows <- function(libraries,take,review=FALSE) {
  d <- as.data.frame(libraries)[take,c("id","cond","pair","prep")]
  rownames(d) <- d$id
  d$group <- ifelse(d$cond=="ctrl","ctrl",ifelse(d$pair %in% c("p3","p4"),"mutDel","mutUndel"))
  if (review) d$group <- ifelse(d$cond=="ctrl","ctrl",ifelse(d$pair %in% c("p3","p4"),"mutA","mutB"))
  for (field in c("cond","pair","prep","group")) d[[field]] <- factor(d[[field]])
  d$cond <- relevel(d$cond,"ctrl")
  d$group <- relevel(d$group,if (review) "mutB" else "ctrl")
  d
}

# Fits return both the full effect table and the coefficient design
# with the exact reference scale for each observation. The significance
# family is the eligible peaks within one count matrix, model and scale.
fit_regions <- function(count,regions,observations,formula,contrast,depth,reference,trend="local") {
  stopifnot(is.integer(count),identical(colnames(count),observations$id),
            !anyDuplicated(regions),nrow(count)==length(regions))
  X <- model.matrix(formula,observations)
  if (qr(X)$rank!=ncol(X)) {
    print(X)
    stop("Non-estimable contrast")
  }
  sf <- relative_factors(count,depth,reference)
  dds <- DESeqDataSetFromMatrix(count,observations,formula)
  if (reference=="rle") {
    native <- estimateSizeFactors(dds)
    stopifnot(max(abs(sf-sizeFactors(native)))<1e-12)
    sf <- sizeFactors(native)
  }
  sizeFactors(dds) <- sf
  fitted <- DESeq(dds,quiet=TRUE,fitType=trend)
  test <- if (is.null(contrast)) results(fitted) else results(fitted,contrast=contrast)
  value <- data.table(peak=regions,log2FC=test$log2FoldChange,pvalue=test$pvalue,padj=test$padj,
                      base_mean=test$baseMean,lfc_se=test$lfcSE)
  up <- sum(value$padj<.05 & value$log2FC>0,na.rm=TRUE)
  down <- sum(value$padj<.05 & value$log2FC<0,na.rm=TRUE)
  list(value=value,observations=observations,design=X,contrast=contrast,
       sf=setNames(as.numeric(sf),observations$id),trend=trend,
       n_positive=sum(rowSums(count>0L)==ncol(count)),up=up,down=down)
}

# Use independent workers only for independent contrasts. Keep the
# argument order fixed so that exported tables are stable across runs.
fit_settings <- function(spec,estimate,workers=1L) {
  results <- parallel::mclapply(seq_len(nrow(spec)),function(i) {
    item <- spec[i]
    answer <- estimate(item)
    cat(paste(unlist(item),collapse=" "),answer$up,"gains",answer$down,"losses\n")
    answer
  },mc.cores=workers,mc.preschedule=FALSE)
  failed <- which(vapply(results,function(x) is.null(x) || inherits(x,"try-error"),logical(1L)))
  if (length(failed)) {
    print(spec[failed])
    stop(as.character(results[[failed[1L]]]))
  }
  summary <- cbind(spec,data.table(up=vapply(results,"[[",0,"up"),down=vapply(results,"[[",0,"down")))
  list(summary=summary,models=results)
}
combine_peaks <- function(models,settings) {
  rbindlist(lapply(seq_along(models),function(i)
    cbind(settings[rep(i,nrow(models[[i]]$value))],models[[i]]$value)))
}
