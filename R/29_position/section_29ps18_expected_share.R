# 29_position/section_29ps18_expected_share.R
# How much of the change in high-side share could arise from the extra mapped fragments alone?
# Unit    one fixed pair of genomic regions in a mapped library, with depth reduction without replacement
# Inputs  29ps17 paired counts at the archived hard and full reference placements
# Outputs 29_position/tables/reference/ cohort-specific effects, support, empty fractions and sampled-depth probabilities
# From research/R in mariner_env run
# Rscript 29_position/section_29ps18_expected_share.R

library(data.table)
setDTthreads(1L)
source("29_position/position_profiles.R")
out <- file.path(position_root,"reference")
cohorts <- readRDS(file.path(out,"paired_profiles.rds"))

# 29ps18.1  Calculate the chance of losing every read in a pair ----
# Draw the number of reads retained by the laboratory reference
# from all full-reference alignments, without replacement.
# For R observed pair reads the empty probability equals
# choose(original - keep,R) / choose(original,R).
no_reads <- function(total,original,keep) {
  stopifnot(keep>0,keep<=original,min(total)>=0,max(total)<=original)
  largest <- max(total)
  k <- seq_len(largest)-1L
  factors <- pmax(0,original-keep-k)/(original-k)
  empty <- c(1,cumprod(factors))
  by_count <- 0:largest
  test <- stats::dhyper(0,by_count,original-by_count,keep)
  stopifnot(max(abs(empty-test))<2e-9)
  data.table(fragments=by_count,probability=empty,hypergeometric=test)
}

# 29ps18.2  Compare unchanged, reference-shifted and reduced-depth quantities ----
# Conditional on a nonempty draw, the expected high-side
# fraction equals the full-depth fraction for equal widths.
# Empty pairs contribute half. Unequal widths do not support
# that identity and get no analytic depth-reduction estimate.
for (group in names(cohorts)) {
  panel <- cohorts[[group]]
  s <- panel$samples
  max_pairs <- Reduce(pmax,lapply(panel$entries,function(x)apply(x$total$full,2L,max)))
  chances <- lapply(seq_len(nrow(s)),function(i)no_reads(max_pairs[i],s$full[i],s$hard[i]))
  labels <- setNames(chances,s$run)
  prefix <- file.path(out,paste0(group,"_"))
  write_precise(rbindlist(labels,idcol="run"),paste0(prefix,"empty_probabilities.tsv"))
  results <- support <- samples <- membership <- list()
  for (entry in panel$entries) {
    d <- entry$units
    high <- entry$share
    totals <- entry$total
    stopifnot(abs(sum(d$weight)-1)<1e-8,all(is.finite(high$hard)),all(is.finite(high$full)))
    complete <- rowSums(totals$hard==0 | totals$full==0)==0L
    for (subset in c("all","equal_width","observed")) {
      if (subset=="equal_width" && entry$tag$region!="gene") next
      use <- d$weight>0
      if (subset=="equal_width") use <- use & d$equal
      if (subset=="observed") use <- use & complete
      q <- d[use]
      tag <- cbind(entry$tag,subset=subset,pairs=nrow(q),n_loci=uniqueN(q$id),
             chromosomes=uniqueN(q$chrom),mass=sum(q$weight))
      valid <- tag$n_loci>=100L && tag$mass>=.15 && tag$chromosomes>=15L
      support[[length(support)+1L]] <- cbind(tag,used=valid)
      if (!valid) next
      # The observed subset can lose a different group of
      # genes at every rotation. Restore equal split totals.
      weight <- q$weight
      if (subset!="all" && tag$region=="gene") {
        sizes <- as.vector(rowsum(weight,q$split))
        stopifnot(length(sizes)==36L,min(sizes)>0)
        weight <- weight/sizes[q$split+1L]/36
      }
      w <- weight/sum(weight)
      membership[[length(membership)+1L]] <- cbind(entry$tag,subset=subset,q[,.(id,split,equal)],mass=w)
      draws <- chromosome_draws(q$chrom)
      values <- list(hard=high$hard[use,],full=high$full[use,])
      values$full_minus_hard <- values$full-values$hard
      if (all(q$equal)) {
        p_empty <- vapply(seq_len(nrow(s)),function(j)
             chances[[j]]$probability[totals$full[use,j]+1L],numeric(sum(use)))
        values$thin <- .5*p_empty+(1-p_empty)*values$full
        values$thin_minus_hard <- values$thin-values$hard
        values$full_minus_thin <- values$full-values$thin
      }

      # 29ps18.3  Use each biological sample once per contrast ----
      # The first-collection P12 sensitivity has two controls
      # and two mutants. Only a full panel would have four of each.
      effects <- list()
      for (method in names(values)) {
        fits <- list()
        for (age in age_names) {
          i <- which(s$stage==if (age=="early") "P12" else "adult")
          meta <- s[i]
          n <- if (age=="early" && group=="first_collection") 2L else 4L
          stopifnot(identical(meta$condition,rep(c("ctrl","mut"),each=n)))
          fit <- fraction_fit(100*values[[method]][,i],w,meta,draws,q$chrom)
          fits[[age]] <- fit
          id <- cbind(tag,method=method,age=age)
          results[[length(results)+1L]] <- cbind(id,fit$row)
          lib <- cbind(id,meta[,.(sample=key,condition,sex,collection)],measure=fit$samples)
          for (ref in c("hard","full"))
             lib[,(paste0(ref,"_empty_weight")):=as.vector(crossprod(w,totals[[ref]][use,i]==0))]
          samples[[length(samples)+1L]] <- lib
        }
        age <- age_difference(fits$early,fits$adult)
        results[[length(results)+1L]] <- cbind(tag,method=method,age="adult_minus_early",age)
        effects[[method]] <- c(fits$early$row$estimate,fits$adult$row$estimate,age$estimate)
      }
      for (comparison in intersect(names(effects),c("full_minus_hard","thin_minus_hard","full_minus_thin"))) {
        columns <- strsplit(comparison,"_minus_",fixed=TRUE)[[1L]]
        stopifnot(max(abs(effects[[columns[1L]]]-effects[[columns[2L]]]-effects[[comparison]]))<1e-9)
      }
    }
  }
  estimates <- rbindlist(results,use.names=TRUE)
  support_table <- rbindlist(support)
  print(support_table)
  print(estimates[scheme %in% c("complete","sequence_none_raw") & subset=="all" & age=="adult",
        .(region,method,n_loci,estimate,low,high,chr_low,chr_high)])
  write_precise(estimates,paste0(prefix,"mask_shares_effects.tsv"))
  write_precise(support_table,paste0(prefix,"mask_shares_support.tsv"))
  write_precise(rbindlist(samples),paste0(prefix,"mask_shares_libraries.tsv.gz"))
  write_precise(rbindlist(membership),paste0(prefix,"mask_shares_membership.tsv.gz"))
  cat(group,nrow(estimates),"estimates saved in",out,"\n")
}
