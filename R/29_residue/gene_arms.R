# 29_residue/gene_arms.R
# Distinguish the RNA contrast of each gene as a whole from
# the comparison of chromatin at three positions within it.
source("29_gene_timing/gene_count_panels.R")
source("29_residue/three_mark_inputs.R")
basic_gene <- c("gene_control","ln_length","pos","hidden","gc","atac_c")
history_marks <- c("ac_c","ac_d","ub_c","ub_d")
gene_key <- c("population","selection","reference","method")
gene_ages <- c("early","adult","adult_minus_early")
gene_fields <- c("early_genotype","adult_genotype","genotype_age_interaction")
selected_gene <- function(phase) fread(file.path(residue_root,paste0("residue_genes_",phase,"_locations.tsv")))
# The RNA model uses all P11–P12 animals and either all adults
# or just those not used to balance existing expression.
rna_reserved <- function(meta) {
  adult <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=4L),c(3,5,6,7))
  meta$stage=="p12" | meta$public_name %in% adult
}
# Count exactly the same physical widths inside the two arms.
# Use the per-kb scaling and +0.025 offset of the three-mark
# study. The 29gt assay table also supports a per-window scale.
location_rates <- function(mark,d) {
  panel <- gene_counts(mark,d)
  s <- copy(panel$meta)
  s[,collection:=as.character(collection)]
  total <- panel$totals$map30
  n <- nrow(s)%/%2L
  stopifnot(identical(s$condition,rep(c("ctrl","mut"),each=n)),all(total==s$map30))
  x <- panel$counts[mode=="map30"]
  values <- counts <- list()
  for (region in gene_regions) {
    block <- x[area==region][match(d$ensembl,ensembl)]
    stopifnot(identical(block$ensembl,d$ensembl),all(block$bp>0))
    if (region=="tss") stopifnot(all(block$bp==2000L))
    if (region=="local") stopifnot(all(block$bp==4001L))
    observed <- as.matrix(block[,s$key,with=FALSE])
    if (region=="local" && mark=="adult") {
      stopifnot(all(rowSums(observed[,1:4])==d$ctrl_total),
                all(rowSums(observed[,5:8])==d$mut_total))
    }
    y <- sweep(observed*1e9,2L,total,"/")/block$bp
    stopifnot(min(y)>=0,all(is.finite(y)))
    values[[region]] <- y
    counts[[region]] <- observed
  }
  list(meta=s,values=values,counts=counts)
}
# Nominated genes can be contrasted against every other
# eligible gene or only the genes meeting the opposite rule.
gene_membership <- function(d,selection,reference) {
  high <- d[[selection]]=="higher"
  low <- if (reference=="lower") d[[selection]]=="lower" else !high
  stopifnot(!any(high & low))
  list(high=high,low=low)
}
