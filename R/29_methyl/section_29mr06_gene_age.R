# 29_methyl/section_29mr06_gene_age.R
# When in development do the four groups differ in whole-gene RNA response?
# Unit    one fixed gene weighting over 760 genes, evaluated at P11–P12 and in adults
# Inputs  29m1 connected gene key, 29gt02 RNA measurements and design, 29mr04 adult comparison
# Outputs 29_methyl/tables/ methyl_gene_age effects and per-library scores, design and sample eligibility
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr06_gene_age.R

library(data.table)
setDTthreads(1L)
source("29_residue/rna_arms.R")
source("29_methyl/outcomes.R")
out <- methyl_root
genes <- fread(file.path(fixed_root,"methyl_keys_genes.tsv"),dec=".")
observations <- gene_age_input()
previous <- fread(file.path(out,"methyl_disjoint_genes_effects.tsv"))[outcome=="gene_RNA"]
w <- arm_weights(genes,genes$landmark)

# 29mr06.1  Use precisely the same gene weights at both ages ----
# The full DESeq2 model is a second readout. Its original
# adjusted effects use every RNA sample, even in a row where
# the sample-level regression holds out some adult controls.
i <- match(genes$landmark,observations$sites$landmark)
stopifnot(!anyNA(i),!anyDuplicated(genes$id10),!anyDuplicated(genes$ensembl),
       identical(genes$id10,observations$sites$id10[i]),identical(genes$ensembl,observations$sites$ensembl[i]),
       identical(rownames(observations$counts)[i],genes$id10))
samples <- observations$meta
expression <- log2(observations$counts[i,]+.5)
fields <- paste0("log2_",gene_fields)
adjusted <- as.matrix(observations$sites[i,..fields])
stopifnot(identical(colnames(expression),samples$accession),ncol(expression)==24L,
          max(abs(adjusted[,2]-adjusted[,1]-adjusted[,3]))<1e-6)
sets <- list(held_adult=rna_reserved(samples),all=!is.na(samples$stage))
stopifnot(sum(sets$held_adult)==18L,sum(samples$stage=="p12")==10L)
print(samples[!sets$held_adult,.(accession,public_name,stage,condition)])
write_precise(cbind(samples[,.(public_name,accession,condition,stage)],held_adult=sets$held_adult),
            file.path(out,"gene_sample_inclusion.tsv"))
draws <- chromosome_draws(genes$chrom)

# 29mr06.2  Separate library uncertainty and uncertainty across chromosomes ----
# Fit the weighted scores jointly with an age interaction,
# then independently at each age. The latter uses separate
# residual variances. Reweight the fitted gene effects across
# whole chromosomes to assess regional dependence.
prior <- arm_levels(adjusted,w,genes$chrom,draws,"difference")
results <- libraries <- list()
for (subset in names(sets)) {
  keep <- sets[[subset]]
  s <- samples[keep]
  x <- rna_design(s)
  raw <- expression[,keep]
  write_precise(cbind(accession=s$accession,as.data.table(x)),file.path(out,paste0("gene_design_",subset,".tsv")))
  coefficients <- gene_coefficients(s,raw)
  by_gene <- arm_levels(coefficients,w,genes$chrom,draws,"difference")
  for (label in rownames(four_comparisons)) {
    a <- four_comparisons[label,]
    h <- as.vector(w%*%a)
    observed <- as.vector(crossprod(h,raw))
    main <- rna_change(observed,x)
    separate <- age_by_library(s,observed)
    paired <- arm_contrast(by_gene,a)
    fixed <- arm_contrast(prior,a)
    stopifnot(max(abs(main$estimate-paired$value))<1e-8,max(abs(separate$estimate-main$estimate))<1e-8)
    if (subset=="held_adult")
      stopifnot(abs(previous[contrast==label,estimate]-main[age=="adult",estimate])<1e-8)
    width <- qt(.975,separate$df)*sqrt(separate$variance)
    interval <- apply(paired$boot,2L,probability_limits)
    original <- apply(fixed$boot,2L,probability_limits)
    results[[length(results)+1L]] <- cbind(subset=subset,contrast=label,main,
        individual_low=separate$estimate-width,individual_high=separate$estimate+width,
        individual_df=separate$df,chr_low=interval[1L,],chr_high=interval[2L,],
        full_adjusted=fixed$value,full_adjusted_low=original[1L,],full_adjusted_high=original[2L,])
    libraries[[length(libraries)+1L]] <- cbind(s[,.(public_name,stage,age_days,condition,sex,birth_date,collection_date)],
                          comparison=subset,contrast=label,observed=observed)
  }
}
table <- rbindlist(results)
print(table[subset=="held_adult" & contrast %in% primary_comparisons[3:4],
         .(age,contrast,estimate,individual_low,individual_high,chr_low,chr_high,full_adjusted)])
write_precise(table,file.path(out,"methyl_gene_age.tsv"))
write_precise(rbindlist(libraries),file.path(out,"methyl_gene_age_libraries.tsv.gz"))
cat("Saved",nrow(table),"age estimates for",nrow(genes),"genes in",out,"\n")
