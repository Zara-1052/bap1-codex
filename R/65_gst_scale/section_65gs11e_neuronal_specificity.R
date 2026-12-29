# 65_gst_scale/section_65gs11e_neuronal_specificity.R
# Is the gene-body decrease stronger among the named neuronal genes?
# Unit    The difference of two gene medians within one adult collection.
# Inputs  70h neuronal symbols, 65gs11b gene ratios, 65gs09a track values and 65gs05 factors.
# Outputs 65_gst_scale/tables/ neuronal_contrast.tsv, neuronal_membership.tsv.gz
#         and neuronal_scaling.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs11e_neuronal_specificity.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_scale/gene_ratios.R")
neuronal <- unique(read.delim("70_purkinje/tables/neuronal_mappings.tsv.gz")$symbol)
genes <- read_scale("gene_ratios.rds")
signal <- read_scale("native_gene_means.rds")
adults <- subset(gst_libraries(),stage=="adult")
factors <- read_scale("percentile_factors.tsv")
divisor <- factors$nf_obs[match(adults$track,factors$track)]
is_neuronal <- genes$gene %in% neuronal
stopifnot(identical(genes$gene,rownames(signal$bins)),all(divisor>0))
cat(sum(is_neuronal),"of",length(neuronal),"neuronal symbols have a measured interval\n")

# 1. A zero in either group can make the log2 ratio nonfinite.
# Retain those exclusion decisions separately for each sample set.
describe <- function(value) {
  valid <- is.finite(value)
  a <- value[valid & is_neuronal]
  b <- value[valid & !is_neuronal]
  data.frame(n_neuronal=length(a),n_other=length(b),median_neuronal=median(a),median_other=median(b),
    difference=median(a)-median(b),frac_neg_neuronal=mean(a<0),frac_neg_other=mean(b<0))
}
rows <- scaling <- list()
membership <- data.frame(gene=genes$gene,neuronal=is_neuronal)
for (endpoint in c("original","restored")) {
  for (batch in unique(adults$batch)) {
    for (kind in c("share","norm","rnorm")) {
      key <- paste(endpoint,kind,batch,sep="__")
      value <- genes$measurements[[key]]
      membership[[key]] <- is.finite(value)
      rows[[key]] <- data.frame(endpoint,batch,scale=kind,describe(value))
    }

    # 2. A single common genotype multiplier shifts every log
    # ratio equally, so it cancels between medians. A separate
    # multiplier for each library can change the arithmetic mean
    # by a different proportion at each gene. Test that distinction
    # with the observed divisors before any rounding of heights.
    control <- adults$batch==batch & adults$genotype=="ctrl"
    mutant <- adults$batch==batch & adults$genotype=="mut"
    original <- if (endpoint=="original") signal$bins else signal$bins_restored
    x <- original[,paste0(adults$track,"__norm")]
    direct <- ratio_by_gene(x,control,mutant)
    equal <- direct+mean(log2(divisor[control]))-mean(log2(divisor[mutant]))
    individual <- ratio_by_gene(sweep(x,2,divisor,"/"),control,mutant)
    rounded <- ratio_by_gene(original[,paste0(adults$track,"__rnorm")],control,mutant)
    effect <- function(x) describe(x)$difference
    scaling[[paste(endpoint,batch)]] <- data.frame(endpoint,batch,
       rpkm=effect(direct),common=effect(equal),per_library=effect(individual),plotted=effect(rounded),
       differing_factors=effect(individual)-effect(equal),remaining=effect(rounded)-effect(individual))
  }
}
results <- bind_rows(rows)
print(results)
print(bind_rows(scaling))
write_precise(results,file.path(scale_tables,"neuronal_contrast.tsv"))
write_precise(membership,file.path(scale_tables,"neuronal_membership.tsv.gz"))
write_precise(bind_rows(scaling),file.path(scale_tables,"neuronal_scaling.tsv"))
cat("Saved neuronal comparisons and scale diagnostics in",scale_tables,"\n")
