# 12_splicing/section_12e_animal_contrasts.R
# Are DNA-enzyme effects sensitive to the choice of RNA feature or normalization?
# Unit    Adult animal, with one estimate per gene and feature
# Inputs  10a library strata, 10e size factors, 12a STAR totals and 12c-d counts
# Outputs 12_splicing/tables/*sensitivity.tsv and adult_targeted_gene_body_effects.tsv
# From research/R run   Rscript 12_splicing/section_12e_animal_contrasts.R

out <- "12_splicing/tables"
samples <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
factors <- read.delim("10_rna/tables/adult_te_size_factors.tsv")
alignment <- read.delim(file.path(out,"adult_original_alignment_qc.tsv"))
write_tsv <- function(x, label) {
  write.table(x,file.path(out,paste0(label,".tsv")),sep = "\t",quote = FALSE,row.names = FALSE)
  cat(sprintf("%s   %d rows\n",label,nrow(x)))
}
# Match every table to the same animal metadata, checking the join before
# dividing by either the all-feature factor or the STAR unique-pair factor.
add_strata <- function(rows) {
  idx <- match(rows$sample,samples$public_name)
  stopifnot(!anyNA(idx), !anyDuplicated(samples$public_name), !anyDuplicated(factors$sample),
            all(samples$condition[idx] == rows$condition), all(samples$age_days[idx] == rows$age_days),
            all(samples$sex[idx] == rows$sex))
  rows$condition <- factor(rows$condition,c("ctrl","mut"))
  rows$stratum <- interaction(rows$age_days, rows$sex, samples$birth_date[idx],
                              samples$collection_date[idx],drop = TRUE)
  rows$sf <- factors$size_factor[match(rows$sample,factors$sample)]
  reads <- alignment$STAR_unique_pairs
  rows$star_sf <- reads[match(rows$sample,alignment$public_name)] / exp(mean(log(reads)))
  stopifnot(all(rows$sf > 0),all(rows$star_sf > 0))
  rows
}

# 12e.1  Contrast a long-associated splice and the shared Dnmt3a junctions
# The diagnostic short splice has too little observed signal to estimate the
# same contrast. Inspect its count before interpreting the two positive sets.
dnmt <- add_strata(read.delim(file.path(out,"dnmt3a_isoform_junctions_per_sample.tsv")))
print(dnmt[c("sample","long_diagnostic_BAM_fragments","short_diagnostic_BAM_fragments")])
dnmt$norm_long <- dnmt$long_diagnostic_BAM_fragments / dnmt$sf
dnmt$norm_common <- dnmt$shared_BAM_fragments / dnmt$sf
dnmt_summary <- list()
for (response in c("norm_long","norm_common")) {
  abundance <- dnmt[[response]]
  stopifnot(all(abundance > 0))
  dnmt$x <- log2(abundance)
  for (formula in c("x~condition","x~stratum+condition")) {
    fit <- lm(as.formula(formula),dnmt)
    effect <- summary(fit)$coefficients["conditionmut", ]
    ci <- confint(fit,"conditionmut")
    control <- dnmt$condition == "ctrl"
    dnmt_summary[[length(dnmt_summary)+1L]] <- data.frame(response, formula,
      n_ctrl = sum(control), n_mut = sum(!control),
      ctrl_geometric_mean = exp(mean(log(abundance[control]))),
      mut_geometric_mean = exp(mean(log(abundance[!control]))),
      log2FoldChange = unname(effect[1]),lfcSE = unname(effect[2]),pvalue = unname(effect[4]),
      ci_low = ci[1],ci_high = ci[2])
  }
}
print(do.call(rbind,dnmt_summary))
write_tsv(do.call(rbind,dnmt_summary),"dnmt3a_junction_sensitivity")

# 12e.2  Compare upstream vs downstream Tet1 coding depth and Tet3 splice ratios
# For the ratio, add 0.5 to the two raw fragment counts separately. For a
# single-isoform response use 0.5 after size-factor normalization instead.
tet <- add_strata(read.delim(file.path(out,"tet_isoform_per_library.tsv")))
stopifnot(all(tet$Tet1_downstream_CDS_depth > 0))
tet$Tet1_upstream_vs_downstream <- log2(tet$Tet1_long_CDS_depth / tet$Tet1_downstream_CDS_depth)
tet$Tet3_short_vs_long <- log2((tet$Tet3_short_junction_BAM_fragments + .5) /
                               (tet$Tet3_long_junction_BAM_fragments + .5))
ratios <- c("Tet1_upstream_vs_downstream","Tet3_short_vs_long")
tet_summary <- list()
for (feature in c(ratios, grep("BAM_fragments",names(tet),value = TRUE))) {
  ratio <- feature %in% ratios
  control <- tet$condition == "ctrl"
  tet$y <- if (ratio) tet[[feature]] else log2(tet[[feature]] / tet$sf + .5)
  fit <- lm(y ~ stratum + condition,tet)
  ci <- confint(fit,"conditionmut")
  tet_summary[[feature]] <- data.frame(feature,
    measurement = if (ratio) "log2 ratio" else "log2(fragment count/sizefactor + .5)",
    control_total = if (ratio) NA_real_ else sum(tet[[feature]][control]),
    mutant_total = if (ratio) NA_real_ else sum(tet[[feature]][!control]),
    control_log2_mean = mean(tet$y[control]),mutant_log2_mean = mean(tet$y[!control]),
    log2_effect = unname(coef(fit)["conditionmut"]),ci95_low = ci[1],ci95_high = ci[2],
    pvalue = summary(fit)$coefficients["conditionmut",4])
}
print(do.call(rbind,tet_summary))
write_tsv(do.call(rbind,tet_summary),"tet_isoform_sensitivity")

# 12e.3  Does the direction depend on whether a fragment touches an exon?
# Require mean support of five fragments for individual features. For the
# intronic/exonic ratio require at least ten in each. Its definition is
# independent of the two library factors. Retain both labels for comparison.
body <- add_strata(read.delim(file.path(out,"adult_targeted_gene_body_counts.tsv")))
features <- c("n_fragments_gene_body","n_exon_any_fragments","n_intronic_only_fragments",
              "n_spliced_fragments","intronic_to_exonic_ratio")
results <- list()
for (gene in unique(body$gene_symbol)) {
  d <- droplevels(body[body$gene_symbol == gene, ])
  for (normalization in c("sf","star_sf")) for (feature in features) {
    if (feature == "intronic_to_exonic_ratio") {
      if (mean(d$n_intronic_only_fragments) < 10 || mean(d$n_exon_any_fragments) < 10) next
      d$y <- log2((d$n_intronic_only_fragments + .5) / (d$n_exon_any_fragments + .5))
      abundance <- NA_real_
    } else {
      abundance <- mean(d[[feature]])
      if (abundance < 5) next
      d$y <- log2(d[[feature]] / d[[normalization]] + .5)
    }
    fit <- lm(y ~ stratum + condition,d)
    ci <- confint(fit,"conditionmut")
    results[[length(results)+1L]] <- data.frame(gene_symbol = gene,normalization,feature,
      mean_raw_fragments = abundance,log2_effect = unname(coef(fit)["conditionmut"]),
      ci95_low = ci[1],ci95_high = ci[2],pvalue = summary(fit)$coefficients["conditionmut",4])
  }
}
effects <- do.call(rbind,results)
print(subset(effects,gene_symbol == "Dnmt3a"))
write_tsv(effects,"adult_targeted_gene_body_effects")
