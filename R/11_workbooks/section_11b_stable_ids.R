# 11_workbooks/section_11b_stable_ids.R
# Which gene is represented by each mixed label in the four RNA workbooks?
# Unit    One distinct workbook label before mapping and one M10 gene for coverage
# Inputs  11a workbook exports, 10a GENCODE table, 10e TE genes, NCBI gene_info
# Outputs 11_workbooks/tables/workbook_*annotation*, mapping and omission audits
# From research/R in cleave run   Rscript 11_workbooks/section_11b_stable_ids.R

suppressPackageStartupMessages(library(dplyr))
out <- "11_workbooks/tables"
rna <- "10_rna/tables"
gene_info <- "/data2/codex/work/retained/rna/reference/Mus_musculus_gene_info.gz"
sources <- c("adult","p12_tads","p12_early_modality","young_vs_adult_ctrl")
write_tsv <- function(x, label) {
  file <- file.path(out, paste0(label, ".tsv"))
  write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("%s   %d rows\n", file, nrow(x)))
}
annotation <- read.delim(file.path(rna, "gencode_vM10_genes_bed_coordinates.tsv"), quote = "")
stopifnot(!anyDuplicated(annotation$gene_id_unversioned))
releases <- lapply(setNames(sources,sources), function(source) {
  read.delim(file.path(out, paste0(source, "_genes.tsv")), quote = "", check.names = FALSE)$gene_symbol
})

# 11b.1  The original labels mix Ensembl identifiers and symbols
# Preserve unresolved and multiply matched labels for inspection.
label_counts <- bind_rows(lapply(sources, function(workbook) {
  x <- releases[[workbook]]
  data.frame(workbook, n_labels = length(x), n_ensmusg_labels = sum(startsWith(x, "ENSMUSG")),
             n_symbol_labels = sum(!startsWith(x, "ENSMUSG")))
}))
print(label_counts)
write_tsv(label_counts,"workbook_mixed_label_audit")
labels <- sort(unique(unlist(releases, use.names = FALSE)), method = "radix")
is_ensembl <- startsWith(labels, "ENSMUSG")
stable <- sub("\\..*", "", labels)
gene_ids <- annotation$gene_id_unversioned
from_m10_symbol <- data.frame(label = annotation$gene_symbol, gid = gene_ids)
direct <- data.frame(label = labels[is_ensembl], gid = stable[is_ensembl]) %>%
  filter(gid %in% gene_ids)
initial_candidates <- bind_rows(direct, filter(from_m10_symbol, !startsWith(label, "ENSMUSG"))) %>%
  group_by(label) %>% summarise(vM10_n_matches = n(), id = if (n() == 1) first(gid) else NA_character_)
annotated_rows <- function(ids) {
  x <- annotation[match(ids, gene_ids), ]
  names(x) <- paste0("vM10_", names(x))
  rownames(x) <- NULL
  x
}
first_map <- data.frame(original_workbook_label = labels,
                        label_type = ifelse(is_ensembl,"ensembl_id","symbol")) %>%
  left_join(initial_candidates, by = c("original_workbook_label" = "label"), relationship = "one-to-one") %>%
  mutate(vM10_n_matches = coalesce(vM10_n_matches, 0L))
initial <- bind_cols(select(first_map, -id), annotated_rows(first_map$id))
initial_missing <- filter(initial, vM10_n_matches != 1)
print(head(initial_missing))
write_tsv(initial, "workbook_gene_label_annotation")

# 11b.2  Recover later official names and aliases through NCBI cross-references
# Keep all candidates rather than letting a many-to-many alias join multiply
# observations. An old symbol, new official symbol and stable ID carry equal
# vetoes if their suggested exact assignments conflict.
reference <- read.delim(gene_info, quote = "", comment.char = "", check.names = FALSE,
                        colClasses = "character", na.strings = character())
split_fields <- function(values) {
  parts <- strsplit(values, "|", fixed = TRUE)
  data.frame(record = rep(seq_along(parts), lengths(parts)), value = unlist(parts, use.names = FALSE))
}
xrefs <- split_fields(reference$dbXrefs) %>% filter(startsWith(value, "Ensembl:")) %>%
  transmute(record, gid = sub("^Ensembl:", "", value)) %>% filter(gid %in% gene_ids)
official_names <- bind_rows(data.frame(record = seq_len(nrow(reference)), label = reference$Symbol),
                            data.frame(record = seq_len(nrow(reference)),
                                       label = reference$Symbol_from_nomenclature_authority))
alias_names <- split_fields(reference$Synonyms) %>% rename(label = value)
linked_names <- function(name_rows) {
  name_rows %>% filter(!label %in% c("", "-"), label %in% labels) %>%
    inner_join(xrefs, by = "record", relationship = "many-to-many") %>% distinct(label, gid)
}
official <- linked_names(official_names)
aliases <- linked_names(alias_names)
exact <- bind_rows(direct, from_m10_symbol, official) %>% distinct(label, gid)

# Assemble a separate field for each source of evidence in the label table.
candidate_ids <- function(rows) {
  rows <- distinct(rows, label, gid) %>% arrange(label, gid)
  lists <- split(rows$gid, rows$label)
  choices <- vapply(lists, paste, character(1), collapse = ",")
  coalesce(unname(choices[match(labels, names(choices))]), "")
}
mapping <- data.frame(original_workbook_label = labels, direct_candidates = candidate_ids(direct),
                      old_symbol_candidates = candidate_ids(from_m10_symbol),
                      current_official_candidates = candidate_ids(official),
                      alias_candidates = candidate_ids(aliases), exact = candidate_ids(exact))
mapping <- mapping %>% mutate(mapping_method = case_when(
  grepl(",", exact, fixed = TRUE) ~ "conflicting_exact_mappings",
  direct_candidates != "" ~ "direct_stable_id",
  old_symbol_candidates != "" ~ "exact_vM10_symbol",
  current_official_candidates != "" ~ "updated_official_symbol",
  grepl(",", alias_candidates, fixed = TRUE) ~ "ambiguous_NCBI_alias",
  alias_candidates != "" ~ "unique_NCBI_alias",
  TRUE ~ "unmapped"),
  assigned = case_when(mapping_method == "unique_NCBI_alias" ~ alias_candidates,
                       exact != "" & mapping_method != "conflicting_exact_mappings" ~ exact,
                       TRUE ~ NA_character_)) %>% relocate(mapping_method, .after = original_workbook_label)
conflicts <- filter(mapping, mapping_method == "conflicting_exact_mappings")
print(head(conflicts))
updated <- bind_cols(select(mapping, -exact, -assigned), annotated_rows(mapping$assigned))
write_tsv(updated, "workbook_gene_label_annotation_updated_symbols")

# 11b.3  Count duplicated mappings within each workbook
# Two different historical strings can identify one M10 gene. Exclude those
# from analyses requiring one unique label per gene.
mapping_audit <- bind_rows(lapply(sources, function(source) {
  matches <- updated[match(releases[[source]], updated$original_workbook_label), ]
  gid <- matches$vM10_gene_id
  repeated <- !is.na(gid) & (duplicated(gid) | duplicated(gid, fromLast = TRUE))
  methods <- count(matches, mapping_method, sort = TRUE)
  data.frame(source, mapping_method = c(methods$mapping_method, "mapped_duplicate_gene_id_rows"),
             n = c(methods$n, sum(repeated)))
}))
print(mapping_audit)
write_tsv(mapping_audit, "workbook_updated_mapping_audit")

# 11b.4  How many high-expression genes are absent from the workbook?
# Here ask merely whether an identifier appears anywhere. A duplicate label
# still establishes representation, even if it prevents one-to-one analyses.
adult_ids <- updated$vM10_gene_id[match(releases$adult, updated$original_workbook_label)]
te <- read.delim(file.path(rna,"adult_te_genes.tsv"))
te$represented <- te$gene_id %in% na.omit(adult_ids)
missing_high <- te %>% filter(baseMean >= 100, !represented) %>%
  select(gene_symbol, gene_id, gene_id_unversioned, chrom, biotype, baseMean, log2FoldChange, padj) %>%
  arrange(desc(baseMean))
print(filter(missing_high, gene_symbol %in% c("Dnmt1","Dnmt3a","Dnmt3b")))
coverage <- list()
for (family in c("all_modeled","protein_coding_modeled")) {
  for (threshold in c(0,10,50,100,500,1000)) {
    keep <- is.finite(te$baseMean) & te$baseMean >= threshold
    if (family == "protein_coding_modeled") keep <- keep & te$biotype == "protein_coding"
    missing <- sum(keep & !te$represented)
    coverage[[length(coverage) + 1L]] <- data.frame(
      feature_set = family, min_te_baseMean = threshold, n = sum(keep),
      missing_from_release = missing, missing_fraction = missing / sum(keep))
  }
}
print(bind_rows(coverage))
write_tsv(bind_rows(coverage), "adult_workbook_release_coverage")
write_tsv(missing_high, "adult_workbook_high_expression_missing_genes")
