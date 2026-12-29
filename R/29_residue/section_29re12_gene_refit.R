# 29_residue/section_29re12_gene_refit.R
# Can the 44-gene expression result be independently recovered from counts and overlap probabilities?
# Unit    one library and one comparison arm under the confirmed-gene selection
# Inputs  29re08 sites, 29re09–11 contrasts, 10 joint RNA counts, 29c12 marker counts
# Outputs 29_residue/tables/ residue_gene_check_*_weights.tsv and residue_gene_check_*_effects.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re12_gene_refit.R

library(data.table)
setDTthreads(1L)
source("29_residue/independent_models.R")
out <- residue_root
rna <- "10_rna/tables"
meta <- fread(file.path(rna,"public_rnaseq_biology.tsv"),colClasses="character")
counts <- fread(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv"))
model <- fread(file.path(rna,"salmon_joint_adjusted_adult_genotype.tsv"))
d <- selected_gene("initial")
observed <- counts[match(d$id10,gene_id)]
rna_values <- log2(.5+as.matrix(observed[,meta$accession,with=FALSE]))
held <- rna_reserved(meta)

# 29re12.1  Reconstruct the selected genes without using a prior call column ----
# Use strict inequalities and both sets of marker measurements.
# The independent gene-level model supplies FDR, never selection.
selected <- d[,use_me1 < -.25 & held_me1 < -.25 & use_k>.1 & held_k>.1 &
                             use_tri < -.1 & held_tri < -.1]
prior <- model[match(d$id10,gene_id)]
stopifnot(identical(selected,d$confirmed=="higher"),sum(held)==18L,all(prior$in_model),
   identical(prior$gene_id_unversioned,d$ensembl),max(abs(prior$log2FoldChange-d$log2_adult_genotype))<1e-7)
down <- prior$log2FoldChange<0 & prior$padj<.05 & !is.na(prior$padj)
print(table(selected,down))

# 29re12.2  Estimate the probability of assignment with a second GLM ----
# Scale each matching variable and include a single intercept.
# Ensure each arm has unit mass before forming a weighted contrast.
for (phase in periods) {
  prefix <- file.path(out,paste0("residue_genes_",phase,"_"))
  weights <- fread(paste0(prefix,"weights.tsv.gz"))[selection=="confirmed" & reference=="others"]
  reported <- fread(paste0(prefix,"rna.tsv"))[selection=="confirmed" & reference=="others"]
  markers <- fread(paste0(prefix,"markers.tsv"))[selection=="confirmed" & reference=="others" & scale=="meanlog"]
  assays <- c("early","adult","me1","ac",if (phase=="ub") "ub")
  ws <- rows <- list()
  for (scope in c("all","located")) {
    keep <- if (scope=="all") rep(TRUE,nrow(d)) else d$at_701
    high <- selected[keep]
    genes <- d[keep]
    matched <- gene_propensity(genes,high)
    panels <- list()
    if (scope=="located") for (mark in assays) panels[[mark]] <- marker_logs(mark,genes)
    for (rule in c("direct","matched")) {
      w <- if (rule=="direct") rep(1,nrow(genes)) else matched
      first <- w*high/sum(w[high])
      other <- w*(!high)/sum(w[!high])
      stored <- weights[population==scope & method==rule]
      stopifnot(identical(stored$id,genes$id10),max(abs(c(sum(first),sum(other))-1))<1e-10)
      ws[[length(ws)+1L]] <- data.table(population=scope,method=rule,n=sum(high),
            higher_error=max(abs(first-stored$higher)),comparison_error=max(abs(other-stored$comparison)))
      arms <- list(higher=first,comparison=other,difference=first-other)

      # 29re12.3  Fit levels and differences with the same sample roster ----
      # RNA has separate P12 and adult variances. The marker
      # checks include each library's regulatory versus gene-body
      # difference. Keep the earlier and later me3 models paired
      # by position before deriving the age interaction.
      for (arm_name in names(arms)) {
        tag <- data.table(population=scope,method=rule,group=arm_name)
        mass <- arms[[arm_name]]
        y <- as.vector(crossprod(mass,rna_values[keep,]))
        for (version in c("all","held")) {
          use <- if (version=="all") rep(TRUE,nrow(meta)) else held
          a <- which(use & meta$stage=="p12")
          b <- which(use & meta$stage=="adult")
          fits <- list(early=direct_fit(meta[a],y[a],TRUE),adult=direct_fit(meta[b],y[b],TRUE))
          fits$adult_minus_early <- age_increment(fits$early,fits$adult)
          for (label in names(fits)) {
            old <- reported[population==scope & method==rule & arm==arm_name & library_set==version & age==label]
            rows[[length(rows)+1L]] <- recheck_row(tag,"RNA","gene",label,version,fits[[label]],old)
          }
        }
        ages <- list()
        for (mark in names(panels)) for (place in names(panels[[mark]]$signal)) {
          value <- crossprod(mass,panels[[mark]]$signal[[place]])
          fit <- direct_fit(panels[[mark]]$meta,value)
          ages[[mark]][[place]] <- fit
          old <- if (arm_name=="difference") markers[method==rule & assay==mark & area==place] else NULL
          rows[[length(rows)+1L]] <- recheck_row(tag,mark,place,"genotype","meanlog",fit,old)
        }
        for (place in names(ages$adult)) {
          age <- age_increment(ages$early[[place]],ages$adult[[place]])
          old <- if (arm_name=="difference")
                    markers[method==rule & assay=="adult_minus_early" & area==place] else NULL
          rows[[length(rows)+1L]] <- recheck_row(tag,"H3K27me3",place,"adult_minus_early","meanlog",age,old)
        }
      }
    }
  }
  refit <- rbindlist(rows)
  diagnostic <- rbindlist(ws)
  stopifnot(max(diagnostic$higher_error,diagnostic$comparison_error)<1e-7)
  print(diagnostic)
  cat(phase,nrow(refit),"fits, largest error",max(refit$maximum_error,na.rm=TRUE),"\n")
  file <- file.path(out,paste0("residue_gene_check_",phase,"_"))
  write_precise(diagnostic,paste0(file,"weights.tsv"))
  write_precise(refit,paste0(file,"effects.tsv"))
}
cat("Saved independent marker and RNA fits in",out,"\n")
