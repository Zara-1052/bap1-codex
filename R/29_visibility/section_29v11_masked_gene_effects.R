# 29_visibility/section_29v11_masked_gene_effects.R
# Do coding-region and marker conclusions depend on which reference the reads see?
# Unit    a log2 density ratio for each adult library, high group over low group
# Inputs  29v10 counts, 29v03 adult assignments, 29c15–17 block weights, 29c14 gene means and 29m04 marker classes
# Outputs 29_visibility/tables/ within_mask_adult_samples.tsv, within_mask_adult_effects.tsv and gene_mask_weights.tsv.gz
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v11_masked_gene_effects.R

library(data.table)
setDTthreads(1L)
source("29_visibility/reference_models.R")
meta <- fread(file.path(out,"mask_h3k27_libraries.tsv"))[stage=="adult"][order(condition,rep)]
meta[,key:=run_accession]
counts <- fread(file.path(out,"within_mask_adult_counts.tsv.gz"))
blocks <- fread(file.path(study_tables,"me1_blocks_positions.tsv.gz"))
genes <- fread(file.path(study_tables,"coding_methyl_forms.tsv.gz"))
markers <- fread("29_marker/tables/marker_recovered.tsv.gz")
me1 <- fread(file.path(study_tables,"me1_within_initial_weights.tsv.gz"))
stopifnot(identical(counts[panel=="block",key],as.character(blocks$block)),
   identical(counts[panel=="gene",key],as.character(genes$id)),
   identical(counts[panel=="reference",key],as.character(markers$id)))

# 29v11.1  Preserve the previous internal block comparisons ----
# The H3K36me2 weights average over 36 training splits.
# For H3K27me1, average across the two halves and sum repeated
# appearances of a block, including its high and low appearances.
k36 <- block_assignments(blocks,orientation_weights("initial"))
select <- me1[mode=="map30" & area=="internal" & match=="position"]
stopifnot(setequal(select$nomination,c("A","B")))
mono <- matrix(0,nrow(blocks),2L,dimnames=list(NULL,c("high","low")))
for (arm in colnames(mono)) {
  index <- match(select[[arm]],blocks$block)
  stopifnot(!anyNA(index),all(blocks$id[index]==select$id))
  total <- rowsum(select$weight/2,index)
  mono[as.integer(rownames(total)),arm] <- total[,1L]
}
print(select[id==select$id[1L],.(id,high,low,weight,nomination)])

# 29v11.2  Define the whole-gene and independent marker arms ----
# Quarter the distribution of the H3K27me1 change only among
# expressed genes at least 100 kb long. Compare gained markers
# to other markers. Keep loss rows in the table at zero weight.
long <- genes$gene_bp>=100000 & genes$expressed
boundary <- quantile(genes$me1[long],c(.25,.75))
gene_high <- long & genes$me1>=boundary[2L]
gene_low <- long & genes$me1<=boundary[1L]
gained <- markers$class=="gain"
other <- markers$class=="other"
stopifnot(sum(gene_high)==368L,sum(gene_low)==368L,sum(gained)==441L,sum(other)==18853L)
gene <- cbind(gene_high/sum(gene_high),gene_low/sum(gene_low))
reference <- cbind(gained/sum(gained),other/sum(other))
weights <- list(k36=k36,me1=mono,gene_me1=gene,gain_ref=reference)
panels <- c(k36="block",me1="block",gene_me1="gene",gain_ref="reference")
cat("H3K27me1 signed quartile limits",boundary,"\n")
print(table(markers$class,useNA="always"))

# 29v11.3  Compute ratios separately on the two references ----
# The paired reference difference is a within-library quantity.
# Its variance is estimated after subtraction. The same
# chromosome draws preserve the covariance of regional estimates.
effects <- libraries <- arms <- list()
for (test in names(weights)) {
  w <- weights[[test]]
  z <- counts[panel==panels[[test]]]
  stopifnot(nrow(z)==nrow(w),min(w)>=0,max(abs(colSums(w)-1))<1e-10)
  arms[[test]] <- cbind(test=test,z[,.(panel,key,chrom,bp)],high=w[,1],low=w[,2])
  draws <- chromosome_draws(z$chrom)
  measures <- density <- list()
  for (ref in mask_labels) {
    columns <- paste0(meta$key,"_",ref)
    y <- 1000*as.matrix(z[,..columns])/z$bp
    measures[[ref]] <- population_contrast(y,w[,1L],w[,2L],z$chrom,draws,"ratio")
    density[[ref]] <- crossprod(w,y)
  }
  measures$full_minus_hard <- profile_difference(measures$full,measures$hard)
  for (ref in names(measures)) {
    score <- measures[[ref]]
    stats <- reference_fit(score$value,meta,score$boot)
    key <- data.table(test=test,method=ref,age="adult")
    signal <- if (ref %in% mask_labels) density[[ref]] else matrix(NA_real_,2L,nrow(meta))
    id <- paste(test,ref)
    effects[[id]] <- cbind(key,stats$row)
    libraries[[id]] <- cbind(key,meta[,.(key,condition,rep)],high_per_kb=signal[1,],
                         low_per_kb=signal[2,],log_ratio=score$value)
  }
}
estimates <- rbindlist(effects)
print(estimates[,.(test,method,estimate,low,high,chr_low,chr_high)])
write_precise(rbindlist(arms),file.path(out,"gene_mask_weights.tsv.gz"))
write_precise(rbindlist(libraries),file.path(out,"within_mask_adult_samples.tsv"))
write_precise(estimates,file.path(out,"within_mask_adult_effects.tsv"))
write_precise(data.table(run=meta$key,library_design(meta)),file.path(out,"gene_mask_design.tsv"))
cat("Saved four matched-reference comparisons in",out,"\n")
