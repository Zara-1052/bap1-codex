# 29_position/section_29ps05_matched_shares.R
# Do the mutant changes in H3K27me3 share persist when other marks have equal shares?
# Unit    an animal's weighted mean high-side share in percent, evaluated by age
# Inputs  29ps04 measured pairs, weights and complete-case indicators
# Outputs 29_position/tables/ pair_shares library, contrast, per-gene measurements and chromosome resamples
# From research/R in mariner_env run
# Rscript 29_position/section_29ps05_matched_shares.R

library(data.table)
setDTthreads(1L)
source("29_position/pair_effects.R")
out <- position_root
baseline_rule <- "sequence_none_raw"

# 29ps05.1  Compute the adult estimate in one setting ----
# Each split receives 1/36 of the mass. Sum its contributions
# within each gene, then estimate the genotype effect on the
# fixed weighted sample means. The age samples are disjoint.
example <- readRDS(paste0(pair_prefix("initial"),"measured.rds"))
draws <- chromosome_draws(example$genes$chrom)
saveRDS(draws,file.path(out,"chromosome_draws.rds"))
w <- example$weights[["both_none_fractions half"]]
y <- example$assays$adult
s <- example$metadata$adult
fit <- fit_pairs(y,w,example$index,s,example$genes,draws)
print(cbind(s[,.(key,condition,collection)],share=fit$fit$samples))
print(fit$fit$row)
print(head(cbind(example$genes,as.data.table(fit$profile))))

# 29ps05.2  Test an assay only where it remains free to vary ----
# Reserve the unused H3K27me3 half at both ages when the
# other controls entered matching. Omit outcomes constrained
# to 50%. Restrict the complete-case sensitivity to H3K27me3.
for (stage in pair_stages) {
  prefix <- pair_prefix(stage)
  panel <- readRDS(paste0(prefix,"measured.rds"))
  q <- panel$genes
  estimates <- measurements <- local <- list()
  for (j in seq_len(nrow(panel$support))) {
    tag <- panel$support[j]
    id <- paste(tag$setting,tag$zero)
    w <- panel$weights[[id]]
    controls <- panel$plan[[tag$rule]]
    fits <- samples <- assays <- list()
    for (mark in names(panel$assays)) {
      if (!mark %in% age_names && (mark %in% controls || tag$zero=="observed")) next
      y <- panel$assays[[mark]]
      meta <- panel$metadata[[mark]]
      if (mark %in% age_names && tag$baseline!="none") {
        use <- halves[[opposite[[tag$baseline]]]]
        meta <- meta[use]
        y <- y[,use]
      }
      stopifnot(identical(meta$key,colnames(y)))
      result <- fit_pairs(y,w,panel$index,meta,q,draws)
      if (tag$setting==baseline_rule && tag$zero=="half") local[[mark]] <- result$profile
      fit <- result$fit
      if (!mark %in% age_names)
        estimates[[length(estimates)+1L]] <- cbind(tag,comparison="position",outcome=mark,fit$row)
      else {
        fits[[mark]] <- fit
        samples[[mark]] <- meta
        assays[[mark]] <- y
      }
      measurements[[length(measurements)+1L]] <- cbind(meta[,.(sample=key,collection,sex,condition)],
                                                    share=fit$samples,tag,outcome=mark)
    }

    # 29ps05.3  Subtract within the same library and resample ----
    # To test the effect of matching, estimate the simpler
    # sequence model on exactly these samples, with the same
    # empty-count choice. Compare the two age effects last.
    for (comparison in c("position","minus_sequence")) {
      if (comparison=="minus_sequence" && tag$setting==baseline_rule) next
      response <- fits
      if (comparison=="minus_sequence") {
        basic <- panel$weights[[paste(baseline_rule,tag$zero)]]
        for (age in age_names) {
          previous <- fit_pairs(assays[[age]],basic,panel$index,samples[[age]],q,draws)$fit
          response[[age]] <- compare_match(fits[[age]],previous,samples[[age]])
        }
      }
      key <- cbind(tag,comparison=comparison)
      for (age in age_names)
        estimates[[length(estimates)+1L]] <- cbind(key,outcome=age,response[[age]]$row)
      interaction <- age_difference(response$early,response$adult)
      estimates[[length(estimates)+1L]] <- cbind(key,outcome="adult_minus_early",interaction)
    }
  }
  summary <- rbindlist(estimates,use.names=TRUE,fill=TRUE)
  mass <- as.vector(rowsum(panel$weights[[paste(baseline_rule,"half")]],panel$index))
  print(summary[zero=="half" & outcome=="adult" & comparison=="position",
       .(setting,genes,effective,validated,estimate,low,high,chr_low,chr_high)])
  write_precise(summary,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(measurements),paste0(prefix,"library.tsv.gz"))
  saveRDS(list(genes=q,measurements=local,mass=mass,meta=panel$metadata),
          paste0(prefix,"local.rds"))
  cat(stage,nrow(summary),"positional effects saved in",out,"\n")
}
