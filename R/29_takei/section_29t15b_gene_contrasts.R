# 29_takei/section_29t15b_gene_contrasts.R
# Does relative proximity to RNAPII and speckles distinguish the selected genes?
# Unit    A gene-level summary of normal imaging, standardized in each cell type.
# Inputs  29t15a exact mapping, 29t02 pooled medians and assigned-spot fractions.
# Outputs 29_takei/tables/transfer/ takei_gene_{median,fraction} effects,
#         individual gene measurements, support and arm and region weights.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t15b_gene_contrasts.R

library(data.table)
setDTthreads(1L)
source("29_takei/gene_images.R")
out <- transfer
coverage <- readRDS(file.path(out,"gene_coverage.rds"))
g <- coverage$genes
locations <- c("body","body_complete","site","tss25")
ids <- colnames(coverage$body)

# 29t15b.1  Follow the projected H3K36me2 comparison through one channel pair ----
# Standardize the RNAPII Ser5-P and SF3A66 profiles separately. Their
# difference summarizes proximity on the scale of each channel's own SD.
# A region contributes only the fraction of measured bases that it covers.
median_image <- gene_profiles("median",ids)
mapping <- gene_mapping(coverage,"body")
per_gene <- as.matrix(mapping$w%*%median_image)
trial <- compare_genes(g,mapping,per_gene,median_image,coverage$weights$K36_high)
print(trial$support)
print(trial$estimate[marker %in% c("Granule_RNAPIISer5-P","Granule_SF3A66","Granule_pol_vs_speckle")])

# 29t15b.2  Change coverage rule, location or gene weights ----
# The 701-gene panel has a specific active site and a mapped
# vM25 start. For Brd and Etv genes ask only the body question,
# with primary, external and external-state adjustment weights.
for (mode in c("median","fraction")) {
  images <- if (mode=="median") median_image else gene_profiles(mode,ids)
  prefix <- file.path(out,paste0("takei_gene_",mode,"_"))
  effect <- support <- mass <- regions <- list()
  for (location in locations) {
    mapping <- gene_mapping(coverage,location)
    y <- as.matrix(mapping$w%*%images)
    if (location=="body") {
      measured <- y
      measured[g$covered==0,] <- NA_real_
      write_precise(cbind(g,as.data.table(measured)),paste0(prefix,"values.tsv.gz"))
    }
    programs <- if (location %in% c("site","tss25")) "K36_high" else names(coverage$weights)
    for (name in programs) {
      key <- data.table(panel=name,location=location)
      record <- compare_genes(g,mapping,y,images,coverage$weights[[name]])
      effect[[length(effect)+1L]] <- cbind(key,record$estimate)
      support[[length(support)+1L]] <- cbind(key,record$support)
      mass[[length(mass)+1L]] <- cbind(key,record$weights)
      regions[[length(regions)+1L]] <- cbind(key,record$regions)
    }
  }
  results <- rbindlist(effect)
  print(results[location=="body" & panel %in% c("K36_high","lab100_primary","lab100_external") &
                marker %in% c("Granule_pol_vs_speckle","Granule_LaminB1")])
  write_precise(results,paste0(prefix,"effects.tsv.gz"))
  write_precise(rbindlist(support),paste0(prefix,"support.tsv"))
  write_precise(rbindlist(mass),paste0(prefix,"weights.tsv.gz"))
  write_precise(rbindlist(regions),paste0(prefix,"region_weights.tsv.gz"))
  cat("Saved",nrow(results),"gene contrasts for",mode,"in",out,"\n")
}
