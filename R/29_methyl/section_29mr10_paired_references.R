# 29_methyl/section_29mr10_paired_references.R
# Could reference masking change the H3K27me3 response in these four arms?
# Unit    one read-matched adult assay under each reference, conditional on the original weights
# Inputs  29v07 paired counts, 29v10 depths, 29w03 window roster and 29m1 selected keys
# Outputs 29_methyl/tables/ methyl_mask effects, samples and unrecovered P12 preparations
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr10_paired_references.R

library(data.table)
setDTthreads(1L)
source("29_methyl/outcomes.R")
out <- methyl_root
mapped <- "29_visibility/tables"
scope <- "adult"
labels <- c("hard","full")
assays <- fread(file.path(mapped,"mask_h3k27_libraries.tsv"))
receipts <- fread(file.path(mapped,"mapping_receipts.tsv"))
depths <- fread(file.path(mapped,paste0("mask_",scope,"_metrics.tsv")))[order(stage,condition,rep)]
previous <- fread(file.path(mapped,paste0("within_mask_",scope,"_checks.tsv")))
units <- fread("29_polycomb/tables/window_rna/mask_units.tsv.gz")[,row:=.I][panel=="summit"]

# 29mr10.1  Only the adult panel has all paired reference data ----
# The all-ages design would require all eight P12 preparations.
# Record missing input rows separately from low-coverage events.
absent <- assays[!receipts,on=c(run_accession="run")]
print(absent[,.(stage,run_accession,label)])
write_precise(absent[,.(stage,run_accession,label)],file.path(out,"missing_references.tsv"))
s <- assays[match(depths$run,run_accession)]
s[,key:=run_accession]
stopifnot(identical(s$label,depths$label),all(s$stage==scope | scope=="all"),
    nrow(units)==5037L,all(units$bp==4001L),!anyDuplicated(units$key))
counts <- lapply(file.path(mapped,paste0(scope,"_counts"),paste0(s$key,".rds")),readRDS)
rates <- list()
for (method_name in labels) {
  depth <- depths[[method_name]]
  checks <- previous[method==method_name][match(s$key,key)]
  stopifnot(all(depth==checks$depth))
  observed <- vapply(counts,function(x)x[units$row,method_name],numeric(nrow(units)))
  rates[[method_name]] <- sweep(observed*1e6,2L,depth,"/")
}

# 29mr10.2  Take the reference difference in the same library ----
# Density ratios cancel per-library normalization. Mean logs
# depend on the offset relative to the depth of the remapped set.
effects <- values <- list()
for (population in c("main","genes")) {
  k <- fread(file.path(fixed_root,paste0("methyl_keys_",population,".tsv")),dec=".")
  i <- match(k$landmark,units$key)
  stopifnot(identical(units$chrom[i],k$chrom),!anyNA(i))
  w <- arm_weights(k,k$landmark)
  draws <- chromosome_draws(k$chrom)
  for (metric in c("ratio","meanlog")) {
    result <- lapply(rates,function(mat) {
      y <- mat[i,]
      if (metric=="meanlog") y <- log2(y+.25)
      arm_levels(y,w,k$chrom,draws,metric)
    })
    result$full_minus_hard <- level_difference(result$full,result$hard)
    for (label in rownames(four_comparisons)) for (ref in names(result)) {
      x <- arm_contrast(result[[ref]],four_comparisons[label,])
      key <- data.table(regions=population,scale=metric,contrast=label,reference=ref)
      values[[length(values)+1L]] <- cbind(key,s[,.(sample=key,stage,condition,rep)],level=x$value)
      by_age <- list()
      for (age in unique(s$stage)) {
        ids <- which(s$stage==age)
        stopifnot(identical(s$condition[ids],rep(c("ctrl","mut"),each=4L)))
        fit <- reference_fit(x$value[ids],s[ids],x$boot[,ids])
        effects[[length(effects)+1L]] <- cbind(key,age=age,fit$row)
        by_age[[age]] <- fit
      }
      if (scope=="all") {
        fit <- reference_age(by_age$P12,by_age$adult)
        effects[[length(effects)+1L]] <- cbind(key,age="adult_minus_early",fit)
      }
    }
  }
}
results <- rbindlist(effects,use.names=TRUE)
print(results[regions=="main" & scale=="meanlog" & contrast %in% c("K_average","M_average"),
       .(contrast,reference,estimate,low,high)])
prefix <- file.path(out,paste0("methyl_mask_",scope,"_"))
write_precise(results,paste0(prefix,"estimates.tsv"))
write_precise(rbindlist(values),paste0(prefix,"samples.tsv.gz"))
cat("Saved",nrow(results),"reference comparisons in",out,"\n")
