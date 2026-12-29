# 65_methylation_context/section_65m13_orthogonal_controls.R
# Does the answer change on the laboratory extracts and among genotype-free contrasts?
# Unit    One complete, unique BED interval in an autosome or X comparison.
# Inputs  65m01 tested coordinate sets and the original laboratory fraction extracts.
# Outputs 65_methylation_context/tables/extract_{partitions,ranks,orthogonal,thresholds}.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m13_orthogonal_controls.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/balanced_splits.R")
meta <- read_meta()
tested <- readRDS(file.path(tables,"tested.rds"))
targets <- c(G="genotype",S="sex",B="batch")
np <- reticulate::import("numpy",convert=FALSE)

# 1. Preserve the laboratory column order in this independent
# calculation. Keep the denominator after removing incomplete rows.
scores <- ranks <- tests <- thresholds <- list()
for (ctx in contexts) for (mark in marks) {
  d <- tested_fractions(ctx,mark,tested[[ctx]])
  aligned <- meta[match(colnames(d$fraction),meta$sample_id),]
  splits <- balanced_splits(aligned)
  terms <- pool_contrasts(aligned)
  for (region in c("autosomes","chrX")) {
    eligible <- if (region=="chrX") d$rows$Chromosome=="X" else d$rows$Chromosome %in% autosomes
    fraction <- d$fraction[eligible & complete.cases(d$fraction),]
    x <- 100*fraction
    tag <- data.frame(context=context_label(ctx),mark,region,n=nrow(x))
    key <- paste(ctx,mark,region)
    change <- split_effects(x,splits)
    centered <- split_effects(sweep(x,2,apply(x,2,median),"-"),splits)
    z <- data.frame(splits$info,msq=colMeans(change^2),msq_centered=colMeans(centered^2),
                    frac_ge2=colMeans(abs(change)>=2))
    scores[[key]] <- data.frame(tag,z,row.names=NULL)
    for (stat in c("msq","msq_centered","frac_ge2")) {
      v <- z[[stat]]
      rank <- rank(-v,ties.method="min")
      positions <- match(names(targets),z$label)
      ranks[[paste(key,stat)]] <- data.frame(tag,stat,factor=unname(targets),rank=rank[positions],
        value=v[positions],median_other=median(v[-positions]),row.names=NULL)
    }

    # 2. Compare to four interactions of equal sum-of-squares. The
    # verifier used a contiguous matrix product for the seven effects
    # but a two-group subtraction to rank the remaining 18 partitions.
    # Use the original BLAS primitive for the historical threshold test.
    contiguous <- np$ascontiguousarray(x)
    contrast <- vapply(seq_len(ncol(terms)),function(k)
      array_from_file(np$matmul(contiguous,terms[,k]))/4,numeric(nrow(x)))
    colnames(contrast) <- colnames(terms)
    stats <- rbind(rms=sqrt(colMeans(contrast^2)),ge2=100*colMeans(abs(contrast)>=2),
                   ge5=100*colMeans(abs(contrast)>=5))
    null <- stats[,4:7]
    other <- z$msq[z$genotype_loading==0]
    tests[[key]] <- data.frame(tag,stat=rownames(stats),stats[,1:3],
      null_min=apply(null,1,min),null_max=apply(null,1,max),
      S_rank_among_S_and_4_interactions=1L+rowSums(null>stats[,"S"]),
      B_rank_among_B_and_4_interactions=1L+rowSums(null>stats[,"B"]),
      S_rank_among_18_genotype_orthogonal_splits=c(1L+sum(other>stats["rms","S"]^2+1e-12),NA,NA),
      row.names=NULL)

    # 3. In the three-decimal extract an exact 2 point gap has an
    # integer contrast of 80 in thousandths summed over four pools.
    # Count changes introduced by comparing floating-point values.
    milli <- round(fraction*1000)
    stopifnot(max(abs(fraction-milli/1000))<1e-12)
    exact <- milli %*% terms
    exact_splits <- milli %*% splits$design
    for (cut in c(2L,5L)) {
      stored <- abs(contrast)>=cut
      fixed <- abs(exact)>=40L*cut
      before <- colMeans(stored)
      after <- colMeans(fixed)
      thresholds[[paste(key,cut)]] <- data.frame(tag,cut,term=colnames(terms),
         equal=colSums(abs(exact)==40L*cut),changed=colSums(fixed!=stored),
         before=100*before,after=100*after,
         tied_rank_before=1L+sum(before[4:7]>before["S"]),
         tied_rank_after=1L+sum(after[4:7]>after["S"]),row.names=NULL)
    }
    scores[[key]]$exact_ge2 <- colMeans(abs(exact_splits)>=80L)
    scores[[key]]$ge2_changed <- colSums((abs(exact_splits)>=80L)!=(abs(change)>=2))
  }
}
orthogonal <- bind_rows(tests)
print(orthogonal %>% filter(stat=="rms",region=="autosomes"))
boundary <- bind_rows(thresholds)
print(boundary %>% filter(term=="S",changed>0))
write_precise(bind_rows(scores),file.path(tables,"extract_partitions.tsv"))
write_precise(bind_rows(ranks),file.path(tables,"extract_ranks.tsv"))
write_precise(orthogonal,file.path(tables,"extract_orthogonal.tsv"))
write_precise(boundary,file.path(tables,"extract_thresholds.tsv"))
cat("Saved all extract partitions, rank comparisons and threshold decisions in",tables,"\n")
