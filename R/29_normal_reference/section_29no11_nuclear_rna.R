# 29_normal_reference/section_29no11_nuclear_rna.R
# Do long genes with different normal H3K27me1 changes also differ in nuclear RNA response?
# Unit    one log abundance per RNA library, contrasted using the same matched genes at both ages
# Inputs  29no09 gene comparisons, 10 nuclear RNA metadata, normalized counts and 29c14 joint model effects
# Outputs 29_normal_reference/tables/ normal_matched_rna estimates, library contrasts and RNA design
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no11_nuclear_rna.R

library(data.table)
setDTthreads(1L)
source("29_residue/rna_arms.R")
source("29_normal_reference/age_matching.R")
out <- normal_root
rna <- "10_rna/tables"
meta <- fread(file.path(rna,"public_rnaseq_biology.tsv"),colClasses="character")
counts <- fread(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv"),dec=".")
d <- measurement_group("long")
comparisons <- readRDS(file.path(out,"pooled_assignments.rds"))
draws <- readRDS(file.path(out,"chromosome_draws.rds"))

# 29no11.1  Align the earlier RNA annotation to the counted coding spans ----
# Stable vM10 IDs connect the same 1,471 vM25 coding genes to
# 24 nuclear RNA samples. Keep the Bap1 coefficient from DESeq2
# separate from the estimate on log normalized counts.
observed <- counts[match(d$id10,gene_id)]
stopifnot(nrow(meta)==24L,setequal(meta$accession,setdiff(names(counts),"gene_id")),
     !anyDuplicated(d$id10),!anyDuplicated(counts$gene_id),identical(observed$gene_id,d$id10))
y <- historical_log(as.matrix(observed[,meta$accession,with=FALSE])+.5)
prior <- as.matrix(d[,.(early_lfc,adult_lfc,interaction_lfc)])
stopifnot(all(is.finite(y)),all(is.finite(prior)))
beta <- gene_coefficients(meta,y)
design <- rna_design(meta)
print(head(design))
write_precise(cbind(accession=meta$accession,as.data.table(design)),file.path(out,"rna_strata.tsv"))
print(head(cbind(d[,.(name,id,id10,adult_lfc)],adult_log=beta[,"adult"])))

# 29no11.2  Fit the positional contrast before testing genotype ----
# Fit the weighted upper-minus-lower expression score per sample,
# using age, sex, birth and collection strata. The two age models
# estimate residual variance separately. Check their coefficients
# against a weighted sum of per-gene fits from one joint model.
estimates <- samples <- list()
for (comparison in comparisons) {
  tag <- comparison$label
  if (tag$population!="long") next
  stopifnot(identical(comparison$key,d$id))
  w <- comparison$w
  signed <- w[,1L]-w[,2L]
  score <- as.vector(crossprod(signed,y))
  fit <- age_by_library(meta,score)
  joint <- as.vector(crossprod(signed,beta))
  adjusted <- as.vector(crossprod(signed,prior))
  stopifnot(max(abs(joint-fit$estimate))<1e-8)
  half <- qt(.975,fit$df)*sqrt(fit$variance)

  # 29no11.3  Reweight both expression arms for each chromosome draw ----
  mass <- chromosome_totals(w,d$chrom,draws)
  high <- chromosome_totals(beta*w[,1L],d$chrom,draws)/mass[,1L]
  low <- chromosome_totals(beta*w[,2L],d$chrom,draws)/mass[,2L]
  limits <- apply(high-low,2L,probability_limits)
  estimates[[length(estimates)+1L]] <- cbind(tag,age=c("early","adult","adult_minus_early"),
         estimate=fit$estimate,low=fit$estimate-half,high=fit$estimate+half,chr_low=limits[1L,],
         chr_high=limits[2L,],adjusted_deseq=adjusted)
  samples[[length(samples)+1L]] <- cbind(meta[,.(public_name,condition,stage,age_days,sex,birth_date,collection_date)],
                                            tag,contrast=score)
}
response <- rbindlist(estimates)
print(response[scale=="density"])
write_precise(response,file.path(out,"normal_matched_rna.tsv"))
write_precise(rbindlist(samples),file.path(out,"normal_matched_rna_libraries.tsv.gz"))
cat("Saved",nrow(response),"RNA contrasts in",out,"\n")
