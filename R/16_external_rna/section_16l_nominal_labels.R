# 16_external_rna/section_16l_nominal_labels.R
# Do equal public replicate numbers predict more similar RNA profiles?
# Unit    Two expression profiles, then one gene in two edgeR designs
# Inputs  10a M10 genes, 16c/d counts, 16j library labels, 16k unblocked and blocked fits
# Outputs 16_external_rna/stages/*/nominal_pair_*, tables/provisional_nominal_*
# From research/R in cleave run   Rscript 16_external_rna/section_16l_nominal_labels.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/match_columns.R")
out <- "16_external_rna/tables"
stages <- "16_external_rna/stages"
models <- "16_external_rna/models"
files <- c(exon = "star_counts_primary.tsv.gz",body = "body_counts_body.tsv.gz",
           introns = "body_counts_introns.tsv.gz")
genes <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv") %>%
  filter(chrom %in% paste0("chr",1:19),biotype == "protein_coding")
membership <- function(stage) read.delim(file.path(stages,stage,"public_contrast_membership.tsv"))
current <- membership("TRAP_KD")
print(with(filter(current,contrast == "top1_2b"),table(condition,rep)))

# 16l.1  Correlate profiles within the matched panel
# Compare departures from each gene's mean separately in each group.
# A technical association with the labels does not establish animal pairing.
nominal_pairs <- function(log_cpm,group,measure) {
  panel <- unique(group$contrast)
  controls <- filter(group,condition == "control") %>% arrange(rep)
  knockdowns <- filter(group,condition == "perturbed") %>% arrange(rep)
  expected <- if (panel == "top1_2b") 7:12 else 1:6
  if (!identical(controls$rep,expected) || !identical(knockdowns$rep,1:6)) {
    cat(panel,"has no corresponding label sequence, skipped\n")
    return(NULL)
  }
  x <- log_cpm[,controls$run_accession]
  y <- log_cpm[,knockdowns$run_accession]
  measurable <- rowMeans(x) >= 1 & rowMeans(y) >= 1
  matrix <- match_expression(x[measurable, ],y[measurable, ])$similarity
  stopifnot(all(is.finite(matrix)))
  # All 720 permutations include the identity. Use the same function to
  # compute the observed and permuted statistic to avoid a numerical tie.
  permutation_scores <- apply(six_columns,1,function(j) mean(matrix[cbind(1:6,j)]))
  observed <- mean(diag(matrix))
  stopifnot(identical(permutation_scores[1],observed))
  qc <- data.frame(panel,measure,n_genes = sum(measurable),observed_mean = observed,
    null_mean = mean(permutation_scores),null_low = unname(quantile(permutation_scores,.025)),
    null_high = unname(quantile(permutation_scores,.975)),
    exact_label_permutation_p = mean(permutation_scores >= observed),best_mean = max(permutation_scores))
  i <- rep(1:6,each = 6)
  j <- rep(1:6,6)
  pair <- data.frame(panel,measure,control = controls$run_accession[i],control_rep = controls$rep[i],
                     perturbed = knockdowns$run_accession[j],perturbed_rep = knockdowns$rep[j],
                     nominal_pair = i == j,residual_correlation = matrix[cbind(i,j)])
  list(qc = qc,pairs = pair,permutations = data.frame(panel,measure,six_columns,score = permutation_scores))
}

# 16l.2  Preserve the first label and its later confirmed name
# The Top1/Top2b control set no longer corresponds to replicate numbers
# seven through twelve. Never assign arbitrary new labels after matching.
log_cpm <- lapply(files,function(file) {
  d <- data.table::fread(file.path(out,file),data.table = FALSE,nThread = 1)
  counts <- as.matrix(d[-1])
  rownames(counts) <- d$gene_id
  log <- log2(sweep(1e6*counts,2,colSums(counts),"/")+.25)
  log[rownames(log) %in% genes$gene_id, ]
})
example <- nominal_pairs(log_cpm$exon,filter(current,contrast == "etv1"),"exon")
print(example$qc)
for (stage in c("fans_provisional","fans_confirmed","TRAP_KD")) {
  m <- membership(stage)
  panels <- intersect(c("etv1_provisional","etv1","top1_2b"),m$contrast)
  comparisons <- list()
  for (measure in names(files)) for (panel in panels) {
    comparison <- nominal_pairs(log_cpm[[measure]],filter(m,contrast == panel),measure)
    if (!is.null(comparison)) comparisons[[length(comparisons)+1L]] <- comparison
  }
  save <- function(field,name) {
    rows <- bind_rows(lapply(comparisons,"[[",field))
    readr::write_tsv(rows,file.path(stages,stage,paste0("nominal_pair_",name,".tsv")))
  }
  save("qc","qc")
  save("pairs","matrix")
  save("permutations","permutations")
}

# 16l.3  Compare inference for genes tested in both designs
# Blocking changes the expression filter as well as the fit. The original
# table counts q < .01 on the intersection. Save the excluded genes too.
summary <- eligibility <- list()
for (measure in names(files)) {
  read_model <- function(variant) {
    data.table::fread(file.path(models,variant,"etv1_provisional_effects.tsv.gz"),data.table = FALSE,nThread = 1)
  }
  primary <- read_model(measure)
  blocked <- read_model(paste0(measure,"_nominal_block"))
  all_genes <- union(primary$gene_id,blocked$gene_id)
  eligibility[[measure]] <- data.frame(gene_id = all_genes,primary = all_genes %in% primary$gene_id,
                                        blocked = all_genes %in% blocked$gene_id)
  common <- inner_join(primary,blocked,by = "gene_id",suffix = c("_primary","_blocked"),relationship = "one-to-one")
  for (model in c("LRT","QL")) {
    field <- if (model == "LRT") "FDR" else "QL_FDR"
    a <- common[[paste0(field,"_primary")]] < .01
    b <- common[[paste0(field,"_blocked")]] < .01
    summary[[length(summary)+1L]] <- data.frame(measure,model,n_primary = nrow(primary),
      n_blocked = nrow(blocked),n_common = nrow(common),effect_r = cor(common$logFC_primary,common$logFC_blocked),
      median_abs_effect_diff = median(abs(common$logFC_primary-common$logFC_blocked)),
      n_primary_q01 = sum(a),n_blocked_q01 = sum(b),n_both = sum(a & b),
      n_primary_only = sum(a & !b),n_blocked_only = sum(!a & b))
  }
}
summary <- bind_rows(summary)
print(summary)
readr::write_tsv(bind_rows(eligibility,.id = "measure"),file.path(out,"provisional_nominal_eligibility.tsv.gz"))
readr::write_tsv(summary,file.path(out,"provisional_nominal_block_agreement.tsv"))
cat("Saved nominal-label checks in",stages,"and",out,"\n")
