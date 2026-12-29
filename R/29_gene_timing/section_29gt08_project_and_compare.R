# 29_gene_timing/section_29gt08_project_and_compare.R
# How much does rematching change the apparent transcriptional difference within the same 701 genes?
# Unit    one gene and one scheme preserving measured promoter and disjoint interior support
# Inputs  29gt03 expressed-gene weights, 29gt06 common profiles and 29gt07 rematched weights
# Outputs 29_gene_timing/tables/ gene_cross_weights, gene_cross_rna summaries and direct model changes
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt08_project_and_compare.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_positions.R")
out <- gene_root
input <- fixed_promoters()
d <- input$sites
refits <- fread(file.path(out,"gene_rematch_weights.tsv.gz"))
boot <- resample_sides(d$chrom)

# 29gt08.1  Restrict prior groups to common genes before normalizing each arm ----
# The projection starts with the 760-gene assignment. The remaining
# models learned both quarters and weights within the common set.
prior <- expressed_weights(d)
print(colSums(prior))
models <- list(projection=sweep(prior,2L,colSums(prior),"/"))
for (label in sort(unique(refits$contrast),method="radix")) {
  x <- refits[contrast==label]
  i <- match(d$landmark,x$landmark)
  stopifnot(!anyNA(i),!anyDuplicated(x$landmark),identical(d$id10,x$id10[i]))
  models[[label]] <- as.matrix(x[i,.(w_high,w_low)])
}
weights <- rbindlist(lapply(models,function(x) {
  stopifnot(all(abs(colSums(x)-1)<1e-10))
  cbind(d[,.(landmark,name,id10)],high=x[,1L],low=x[,2L])
}),idcol="scheme")
print(weights[,.N,by=scheme])
write_precise(weights,file.path(out,"gene_cross_weights.tsv.gz"))

# 29gt08.2  Separate direction from size of the RNA change ----
# These are weighted fractions for the binary outcomes. The three
# continuous coefficients are adjusted gene-level log2 fold changes.
outcomes <- list(early=d$log2_early_genotype,adult=d$log2_adult_genotype,
                 adult_minus_early=d$log2_genotype_age_interaction)
for (label in names(outcomes)) {
  outcomes[[paste0(label,"_negative")]] <- as.numeric(outcomes[[label]]<0)
  outcomes[[paste0(label,"_below_half")]] <- as.numeric(outcomes[[label]] < -.5)
}
rna <- samples <- fitted <- list()
for (label in names(models)) {
  w <- models[[label]]
  estimates <- rbindlist(lapply(outcomes,gene_contrast,w=w,boot=boot),idcol="measure")
  setnames(estimates,"estimate","difference")
  rna[[label]] <- estimates
  samples[[label]] <- colSums((w[,1L]-w[,2L])*log2(1+input$counts))
  fitted[[label]] <- rna_change(samples[[label]],input$design)
}
write_precise(rbindlist(rna,idcol="scheme"),file.path(out,"gene_cross_rna.tsv"))
write_precise(rbindlist(fitted,idcol="scheme"),file.path(out,"gene_cross_rna_model.tsv"))
write_precise(cbind(input$meta[,.(accession)],as.data.table(samples)),file.path(out,"gene_model_samples.tsv"))

# 29gt08.3  Compare each adjustment to early RNA in the very same resamples ----
# A positive change means the rematched adult coefficient difference
# is less negative than the one obtained by controlling early RNA alone.
reference <- "early_RNA"
adult <- outcomes$adult
resampled <- function(w) {
  values <- boot(w*adult)/boot(w)
  values[,1L]-values[,2L]
}
direct <- list()
prior <- models[[reference]]
comparison <- setdiff(names(models),c("projection","same_genes",reference))
for (label in comparison) {
  w <- models[[label]]
  delta <- resampled(w)-resampled(prior)
  limits <- as.numeric(quantile(delta,c(.025,.975),type=7))
  point <- sum(((w[,1L]-w[,2L])-(prior[,1L]-prior[,2L]))*adult)
  estimate <- rna_change(samples[[label]]-samples[[reference]],input$design)[age=="adult"]
  direct[[label]] <- data.table(reference=reference,estimate=point,chr_low=limits[1L],chr_high=limits[2L],
        library=estimate$estimate,low=estimate$low,high=estimate$high)
}
changes <- rbindlist(direct,idcol="scheme")
print(changes)
write_precise(changes,file.path(out,"gene_cross_adjustment.tsv"))
cat("Saved",nrow(weights),"model-specific gene weights in",out,"\n")
