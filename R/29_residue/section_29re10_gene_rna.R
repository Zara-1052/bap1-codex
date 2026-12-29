# 29_residue/section_29re10_gene_rna.R
# Do held RNA libraries show a larger deficit in the genes with confirmed marker changes?
# Unit    one weighted mean per library, age and three-mark assignment
# Inputs  29re07 24-library expression data and 29re09 direct and adjusted gene weights
# Outputs 29_residue/tables/ transcript effects, sample scores and complete or held RNA designs
# From research/R in mariner_env run
# Rscript 29_residue/section_29re10_gene_rna.R

library(data.table)
setDTthreads(1L)
source("29_residue/rna_arms.R")
out <- residue_root
y <- readRDS(file.path(out,"rna_observations.rds"))
meta <- y$meta
reserved <- rna_reserved(meta)

# 29re10.1  Withhold four adult pairs from the baseline match ----
# The remaining three control libraries informed matching. All ten
# P11–P12 samples enter both versions. Use a joint model to verify
# the contrast and two separate fits to estimate uncertainty.
audit <- meta[,.(stage,condition,selected=reserved)]
print(audit[,.(n=.N,kept=sum(selected)),by=.(stage,condition)])
stopifnot(sum(audit$selected)==18L)
for (name in c("all","held")) {
  s <- if (name=="all") meta else meta[reserved]
  x <- rna_design(s)
  write_precise(cbind(s[,.(public_name,stage,condition)],as.data.table(x)),
      file.path(out,paste0("rna_design_",name,".tsv")))
}
primary <- selected_gene("initial")
stopifnot(identical(primary$landmark,y$landmark))
group <- primary$confirmed=="higher"
high <- colMeans(y$raw[group,])
low <- colMeans(y$raw[!group,])
print(age_by_library(meta[reserved],(high-low)[reserved]))

# 29re10.2  Measure both arm levels and their difference ----
# Resample the same genes by chromosome before taking age
# differences. The full_gene_model column remains the adjusted
# DESeq2 output even if the separate RNA fit is restricted.
for (phase in periods) {
  d <- selected_gene(phase)
  prefix <- file.path(out,paste0("residue_genes_",phase,"_"))
  weights <- fread(paste0(prefix,"weights.tsv.gz"))
  analyses <- list()
  for (cohort in c("all","located")) {
    keep <- if (cohort=="all") rep(TRUE,nrow(d)) else d$at_701
    genes <- d[keep]
    w <- weights[population==cohort]
    groups <- split(w,by=gene_key)
    draws <- chromosome_draws(genes$chrom)
    for (id in names(groups)) {
      z <- groups[[id]]
      key <- z[1L,..gene_key]
      stopifnot(identical(z$landmark,genes$landmark),identical(z$id,genes$id10))
      matrix <- as.matrix(z[,.(higher,comparison)])
      analyses[[id]] <- gene_rna(genes,meta,y$raw[keep,],y$prior[keep,],matrix,draws,key)
    }
  }
  effects <- rbindlist(lapply(analyses,"[[","effects"))
  samples <- rbindlist(lapply(analyses,"[[","individual"))
  print(effects[population=="all" & selection=="confirmed" & library_set=="held" & arm=="difference",
         .(method,age,estimate,low,high,chr_low,chr_high,full_gene_model)])
  write_precise(effects,paste0(prefix,"rna.tsv"))
  write_precise(samples,paste0(prefix,"rna_libraries.tsv.gz"))
  cat(phase,nrow(effects),"RNA contrasts and",nrow(samples),"library observations in",out,"\n")
}
