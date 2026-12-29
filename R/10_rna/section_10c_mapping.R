# 10_rna/section_10c_mapping.R
# Are there different proportions of transcriptome-compatible reads by genotype?
# Unit    One run with one measured fraction of all submitted read pairs
# Input   10a sample tables and the complete 24-library Salmon release
# Output  10_rna/tables/public_salmon_qc.tsv and public_salmon_mapping_condition_summary.tsv
# From research/R run   Rscript 10_rna/section_10c_mapping.R

suppressPackageStartupMessages(library(dplyr))
out <- "10_rna/tables"
quant_root <- "/data2/codex/work/retained/rna/public_salmon"
samples <- read.delim(file.path(out, "public_rnaseq_biology.tsv"))
library_key <- read.delim(file.path(out, "public_rnaseq_samples.tsv"))

# 10c.1  Check the archive pair denominator and library orientation
# Use the index-wide transcript list as well as its length. An equal number
# of transcripts could still hide a different reference.
runs <- samples %>%
  left_join(select(library_key, accession, route, read_count, base_count),
            by = "accession", relationship = "one-to-one")
tx <- read.delim(file.path(out, "gencode_vM10_transcript_gene.tsv"))
index_ids <- data.table::fread(file.path(quant_root, runs$accession[1], "quant.sf"),
                               select = "Name", nThread = 1)$Name
stopifnot(!anyDuplicated(index_ids), all(index_ids %in% tx$transcript_id))
cat(sprintf("%d indexed transcripts, %d annotated transcripts outside the index\n",
            length(index_ids), length(setdiff(tx$transcript_id, index_ids))))

read_mapping <- function(run) {
  path <- file.path(quant_root, run$accession)
  f <- file.path(path, "quant.sf")
  meta <- jsonlite::read_json(file.path(path, "aux_info/meta_info.json"), simplifyVector = TRUE)
  quant <- data.table::fread(f, data.table = FALSE, nThread = 1)
  if (!identical(names(quant), c("Name","Length","EffectiveLength","TPM","NumReads")) ||
      !identical(quant$Name, index_ids) || meta$num_processed != run$read_count ||
      meta$percent_mapped <= 0 || meta$percent_mapped > 100 || meta$library_types != "ISR") {
    print(run)
    stop("Check index, count and inferred orientation for ", f)
  }
  data.frame(run[c("accession","public_name","stage","condition","age_days","sex","route")],
             archive_read_pairs = run$read_count, processed_pairs = meta$num_processed,
             mapped_pairs = meta$num_mapped, percent_mapped = meta$percent_mapped,
             library_types = meta$library_types, salmon_version = meta$salmon_version,
             n_transcripts = nrow(quant), n_decoy_targets = meta$num_decoy_targets,
             quant_sf_sha256 = digest::digest(file = f, algo = "sha256"))
}
mapping <- bind_rows(lapply(seq_len(nrow(runs)), function(i) read_mapping(runs[i, ])))
print(mapping %>% group_by(stage, condition) %>%
        summarise(n = n(), low = min(percent_mapped), typical = mean(percent_mapped),
                  high = max(percent_mapped), .groups = "drop"))
write.table(mapping, file.path(out, "public_salmon_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 10c.2  Estimate changes in percentage points, using one observation per animal
# The early cohort spans two days. In adults use age, sex and common dates to
# define strata. Neither design assumes a litter assignment.
mapping$condition <- factor(mapping$condition, c("ctrl","mut"))
mapping$age <- factor(mapping$age_days)
mapping$sex <- factor(mapping$sex)
mapping$stratum <- interaction(mapping$age_days, mapping$sex, runs$birth_date,
                               runs$collection_date, drop = TRUE)
mapping_contrasts <- list()
for (age_group in c("p12","adult")) {
  at_age <- droplevels(subset(mapping, stage == age_group))
  basic <- lm(percent_mapped ~ condition, at_age)
  adjusted <- if (age_group == "p12") {
    lm(percent_mapped ~ age + sex + condition, at_age)
  } else {
    lm(percent_mapped ~ stratum + condition, at_age)
  }
  for (model in c("unadjusted","adjusted")) {
    fit <- if (model == "adjusted") adjusted else basic
    interval <- confint(fit, "conditionmut")
    mapping_contrasts[[paste(age_group, model)]] <- data.frame(
      stage = age_group, model,
      ctrl_mean_percent = mean(at_age$percent_mapped[at_age$condition == "ctrl"]),
      mut_mean_percent = mean(at_age$percent_mapped[at_age$condition == "mut"]),
      mutant_control_percentage_point_difference = unname(coef(fit)["conditionmut"]),
      ci95_low = interval[1], ci95_high = interval[2],
      pvalue = summary(fit)$coefficients["conditionmut", "Pr(>|t|)"])
  }
}
differences <- bind_rows(mapping_contrasts)
print(differences)
write.table(differences, file.path(out, "public_salmon_mapping_condition_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved library and mapping estimates to", out, "\n")
