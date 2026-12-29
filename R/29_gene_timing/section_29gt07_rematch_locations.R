# 29_gene_timing/section_29gt07_rematch_locations.R
# Does balancing early RNA, promoter signal or interior signal remove the RNA difference?
# Unit    one rematched gene from the 701 with a distinct promoter and at least five disjoint interior tiles
# Inputs  29gt06 full position profiles, 29gt03 matching method and the 24-library RNA model
# Outputs 29_gene_timing/tables/ gene_rematch estimates, RNA model, split assignments and pooled weights
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt07_rematch_locations.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_positions.R")
out <- gene_root
input <- fixed_promoters()
d <- input$sites
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
measure <- c(paste0("log2_",rna_terms),"early_start","local_me3_change","local_ac_change","local_ub_change",
   "local_k36me2_change","tss_ac_change","tss_me3_change","tss_ub_change","tss_z_change","tss_atac_change",
   "interior_me3_change","interior_ac_change","interior_ub_change","interior_z_change","interior_atac_change")
boot <- resample_sides(d$chrom)

# 29gt07.1  Specify which measurements are held equal between gene groups ----
# A coefficient constrained by construction should approach zero.
# Read the other outcomes to assess what a particular adjustment
# can explain. Neither the summit nor the promoter was randomized.
early <- c("early_start","log2_early_genotype")
marks <- c("ac","ub","me3","atac","z")
terms_at <- function(area) paste(area,rep(marks,each=2L),c("start","change"),sep="_")
adjustment <- list(same_genes=character(),early_RNA=early,
     early_RNA_and_local=c(early,"e_me3_c","e_me3_d","e_ub_c","e_ub_d","e_ac_c","e_ac_d"),
     promoter_H3K27=c(early,"tss_me3_start","tss_me3_change"),
     promoter_ac=c(early,"tss_ac_start","tss_ac_change"),
     promoter=c(early,terms_at("tss")),body=c(early,terms_at("interior")))
# The first version stopped after separate promoter and body tests.
# The later joint model keeps both sets, with early RNA entered once.
adjustment$both <- unique(c(adjustment$promoter,adjustment$body))
print(adjustment$both)

# 29gt07.2  Re-select the quartiles and balance gene groups within this roster ----
# A separate RNA regression below uses the log count of each
# selected gene in every library. Chromosome limits resample genes
# in their original chromosome groups while keeping fits fixed.
weights <- estimates <- rna <- fits <- list()
for (group in names(adjustment)) {
  fit <- gene_assignment(d,group,extra=adjustment[[group]],workers=workers)
  x <- fit$weights
  weights[[group]] <- cbind(d[,.(landmark,id10)],w_high=x[,1L],w_low=x[,2L])
  estimates[[group]] <- rbindlist(lapply(measure,function(field) {
    stopifnot(all(is.finite(d[[field]])))
    cbind(measure=field,gene_contrast(d[[field]],x,boot))
  }))
  score <- colSums((x[,1L]-x[,2L])*log2(1+input$counts))
  rna[[group]] <- rna_change(score,input$design)
  cat(group,nrow(fit$support),"supported splits, adult RNA difference",
      estimates[[group]][measure=="log2_adult_genotype",estimate],"\n")
  fits[[group]] <- fit
}
write_precise(rbindlist(estimates,idcol="contrast"),file.path(out,"gene_rematch.tsv"))
write_precise(rbindlist(rna,idcol="contrast"),file.path(out,"gene_rematch_rna.tsv"))
write_precise(rbindlist(weights,idcol="contrast"),file.path(out,"gene_rematch_weights.tsv.gz"))
write_precise(rbindlist(lapply(fits,"[[","support")),file.path(out,"gene_rematch_splits.tsv.gz"))
write_precise(rbindlist(lapply(fits,"[[","errors")),file.path(out,"gene_rematch_failures.tsv"))
saveRDS(lapply(fits,"[[","membership"),file.path(out,"gene_rematch_members.rds"))
cat("Saved",length(fits),"rematching models in",out,"\n")
