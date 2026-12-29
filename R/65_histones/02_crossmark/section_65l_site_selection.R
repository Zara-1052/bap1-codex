# 65_histones/02_crossmark/section_65l_site_selection.R
# Would the samples separate if every tested site entered PCA?
# Unit    One library score on a component, with one column per tested
#         peak before restricting to lab-significant sites.
# Inputs  65h4 Q15 counts, 65i tested keys, 65j eligible libraries.
# Outputs 65_histones/02_crossmark/tables/{pca_scores,pca_summary}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65l_site_selection.R

source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
libraries <- read.delim(file.path(out,"library_sizes.tsv"))
panels <- read.delim(file.path(out,"panels.tsv"))
panels <- panels[1:4,]
# The original audit used half-count log CPM. The independent review
# approximated the DiffBind floor of one normalized count.
panel_pca <- function(panel,coordinate,method) {
  input <- file.path(out,"models",paste0(coordinate,"_q15"),panel$analysis,"input.rds")
  x <- readRDS(input)
  l <- libraries[libraries$mark==panel$mark,]
  if (method=="floor") l <- l[order(l$sample),]
  counts <- x$y[,l$sample]
  depth <- l$frag_autosomal_q15
  if (method=="cpm") {
    scores <- log2(sweep(counts+.5,2,depth,"/")*1e6)
    selected <- x$lab$FDR<.05
  } else {
    scores <- log2(pmax(sweep(counts,2,depth/mean(depth),"/"),1))
    selected <- x$lab$FDR<=.05
  }
  mut <- l$genotype=="mut"
  date <- factor(l$date)

  # 1. Center each feature across libraries. Equal variance scaling
  # would give low and high variability peaks the same influence.
  one_pca <- function(use,subset) {
    samples <- t(scores[use,,drop=FALSE])
    fit <- prcomp(samples,center=TRUE,scale.=FALSE)
    variance <- fit$sdev^2/sum(fit$sdev^2)
    pcs <- fit$x[,1:3]
    coordinates <- data.frame(analysis=panel$analysis,coordinate,method,subset,
      sample=l$sample,genotype=l$genotype,date=l$date,pcs)

    # 2. Eigenvectors can reverse sign. Separation requires strictly
    # disjoint genotype ranges. The date model includes an intercept.
    describe_pc <- function(k) {
      component <- pcs[,k]
      separated <- min(component[mut])>max(component[!mut]) ||
                   max(component[mut])<min(component[!mut])
      data.frame(analysis=panel$analysis,coordinate,method,subset,n_sites=sum(use),
        pc=k,var_explained=variance[k],genotype_perfectly_separated=separated,
        abs_r_genotype=abs(cor(component,as.numeric(mut))),
        r2_collection_date=summary(lm(component~date))$r.squared)
    }
    list(coordinates=coordinates,summary=do.call(rbind,lapply(1:3,describe_pc)))
  }
  all <- one_pca(rep(TRUE,nrow(counts)),"all_tested")
  restricted <- one_pca(selected,"lab_FDR05_only")
  list(scores=rbind(all$coordinates,restricted$coordinates),
       summary=rbind(all$summary,restricted$summary))
}

# 3. Inspect the original 4H separation on all sites and the selected
# set. Retain the ATAC, reciprocal and BED sensitivity comparisons.
four_h <- panel_pca(panels[2,],"lab","floor")
print(four_h$summary)
results <- list()
for (edge in c("lab","bed")) {
  for (i in seq_len(nrow(panels))) {
    results[[length(results)+1L]] <- panel_pca(panels[i,],edge,"cpm")
    if (i<=2L) results[[length(results)+1L]] <- panel_pca(panels[i,],edge,"floor")
  }
}
scores <- do.call(rbind,lapply(results,"[[","scores"))
components <- do.call(rbind,lapply(results,"[[","summary"))
write_precise(scores,file.path(out,"pca_scores.tsv"))
write_precise(components,file.path(out,"pca_summary.tsv"))
cat("Saved",nrow(scores),"sample positions and",nrow(components),"component summaries in",out,"\n")
