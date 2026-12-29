# 11_workbooks/section_11c_library_identity.R
# Which workbook library corresponds to each deposited animal?
# Unit    Library pairs compared across genes within one genotype
# Inputs  11a releases, 11b updated IDs, 10a manifest, 10d and 10e counts
# Outputs 11_workbooks/tables/*fingerprint_correlations.tsv, *library_matches.tsv
#         and public_salmon_rna_sex_checks.tsv
# From research/R in cleave run   Rscript 11_workbooks/section_11c_library_identity.R

suppressPackageStartupMessages(library(dplyr))
out <- "11_workbooks/tables"
rna <- "10_rna/tables"
abundance <- 50
y_markers <- c("Kdm5d","Eif2s3y","Uty","Ddx3y")
read_table <- function(file, root = out) read.delim(file.path(root,file), check.names = FALSE, quote = "")
write_tsv <- function(x, name) {
  write.table(x, file.path(out,paste0(name,".tsv")), row.names = FALSE, quote = FALSE, sep = "\t")
  cat(sprintf("%s   %d rows\n", name, nrow(x)))
}
unique_id <- function(x) !is.na(x) & !duplicated(x) & !duplicated(x, fromLast = TRUE)
metadata <- read_table("public_rnaseq_biology.tsv", rna)
annotations <- read_table("gencode_vM10_genes_bed_coordinates.tsv", rna)
symbols <- annotations[unique_id(annotations$gene_symbol), ]
workbook <- read_table("adult_genes.tsv")
te <- read_table("adult_te_genes.tsv", rna)

# 11c.1  Adult workbook versus genomic counts
# Match high-expression genes in both sources and remove each gene's within-
# genotype mean on the log2(count + 1) scale. A shared abundance range alone
# cannot create a match. Check the strongest correlation in both directions.
usable_te <- te[unique_id(te$gene_symbol) & !is.na(te$baseMean), ]
adult_common <- intersect(workbook$gene_symbol, usable_te$gene_symbol)
old <- workbook[match(adult_common, workbook$gene_symbol), ]
new <- usable_te[match(adult_common, usable_te$gene_symbol), ]
stopifnot(identical(old$gene_symbol, new$gene_symbol))
library_fingerprint <- function(historical, independent) {
  x <- as.matrix(historical)
  y <- as.matrix(independent)
  keep <- rowMeans(x) > abundance & rowMeans(y) > abundance
  x <- log2(x[keep, , drop = FALSE] + 1)
  y <- log2(y[keep, , drop = FALSE] + 1)
  residual_x <- x - rowMeans(x)
  residual_y <- y - rowMeans(y)
  r <- cor(residual_x, residual_y)
  list(n = sum(keep), included = keep, correlation = r,
       old_best = apply(r, 1, which.max), new_best = apply(r, 2, which.max))
}
# Example from control libraries. Rows are old labels and columns are new.
control_check <- library_fingerprint(old[grep("^ctrl", names(old))],
                                     new[grep("^normalized_.*Ctrl[0-9]+$", names(new))])
print(round(control_check$correlation, 3))
print(head(adult_common[control_check$included]))
adult_matches <- list()
for (group in c("ctrl","mut")) {
  a <- grep(paste0("^",group), names(old), value = TRUE)
  b <- grep(paste0("^normalized_.*", if (group == "ctrl") "Ctrl" else "Mut", "[0-9]+$"),
            names(new), value = TRUE)
  stopifnot(length(a) == 7L, length(b) == 7L)
  fp <- library_fingerprint(old[a],new[b])
  r <- fp$correlation
  write_tsv(data.frame(old_library = rownames(r), r),
            paste0("adult_workbook_te_",group,"_fingerprint_correlations"))
  j <- fp$old_best
  adult_matches[[group]] <- data.frame(
    genotype = group, workbook_sample = a, te_sample = sub("normalized_", "", b[j]),
    n_genes = fp$n, correlation = r[cbind(seq_along(a), j)],
    next_best_correlation = apply(r, 1, function(x) sort(x, decreasing = TRUE)[2]),
    mutual_best = fp$new_best[j] == seq_along(a))
}
adult_key <- bind_rows(adult_matches) %>%
  left_join(metadata, by = c("te_sample" = "public_name"), keep = TRUE, relationship = "one-to-one")
stopifnot(!anyNA(adult_key$accession))
print(select(adult_key, workbook_sample, te_sample, correlation, mutual_best))
write_tsv(adult_key, "adult_workbook_te_library_matches")

# 11c.2  Can both early workbook versions describe the public libraries?
# Count grids agree at the shared entries. Add the alternate mutant 6 to
# make six possible mutant libraries and compare each of the five deposits.
tads <- read_table("p12_tads_inferred_integer_counts.tsv")
alternate <- read_table("p12_early_modality_inferred_integer_counts.tsv")
shared <- intersect(tads$gene_symbol, alternate$gene_symbol)
early <- tads[match(shared,tads$gene_symbol), ]
early$young_mut_6 <- alternate$mut_6_P12[match(shared,alternate$gene_symbol)]
names(early) <- sub("^young_","",names(early))
early_public <- read_table("salmon_p12_unadjusted_normalized_counts.tsv", rna)
early_public$gene_symbol <- symbols$gene_symbol[match(early_public$gene_id,symbols$gene_id)]
eligible_names <- intersect(early$gene_symbol, early_public$gene_symbol)
early <- early[match(eligible_names,early$gene_symbol), ]
early_public <- early_public[match(eligible_names,early_public$gene_symbol), ]
stopifnot(identical(early$gene_symbol, early_public$gene_symbol))
early_matches <- list()
for (group in c("ctrl","mut")) {
  a <- grep(paste0("^",group), names(early), value = TRUE)
  b <- filter(metadata, stage == "p12", condition == group)$accession
  stopifnot(length(a) == if (group == "mut") 6L else 5L, length(b) == 5L)
  fp <- library_fingerprint(early[a],early_public[b])
  r <- fp$correlation
  write_tsv(data.frame(old_library = rownames(r), r),
            paste0("p12_workbook_salmon_",group,"_fingerprint_correlations"))
  i <- fp$new_best
  early_matches[[group]] <- data.frame(
    condition = group, old_sample = a[i], accession = b, n_genes = fp$n,
    correlation = r[cbind(i, seq_along(b))],
    second_best = apply(r, 2, function(x) sort(x, decreasing = TRUE)[2]),
    mutual_best = fp$old_best[i] == seq_along(b))
}
early_key <- bind_rows(early_matches) %>%
  left_join(select(metadata, accession, public_name, age_days, sex),
            by = "accession", relationship = "one-to-one") %>%
  mutate(unique_old_match = unique_id(old_sample))
print(early_key)
not_deposited <- setdiff(names(early)[-1L],early_key$old_sample)
cat("Candidate without a match", toString(not_deposited), "\n")
write_tsv(early_key,"p12_workbook_salmon_library_matches")

# 11c.3  Challenge the adult matches with Salmon using unique stable IDs
crosswalk <- read_table("workbook_gene_label_annotation_updated_symbols.tsv")
workbook$gene_id <- crosswalk$vM10_gene_id[match(workbook$gene_symbol,crosswalk$original_workbook_label)]
resolved <- workbook[unique_id(workbook$gene_id), ]
adult_public <- read_table("salmon_adult_unadjusted_normalized_counts.tsv",rna)
shared_ids <- intersect(resolved$gene_id,adult_public$gene_id)
independent <- list()
for (group in c("ctrl","mut")) {
  matched <- filter(adult_key, genotype == group) %>% arrange(workbook_sample)
  x <- resolved[match(shared_ids,resolved$gene_id), matched$workbook_sample]
  y <- adult_public[match(shared_ids,adult_public$gene_id), matched$accession]
  fp <- library_fingerprint(x,y)
  r <- fp$correlation
  write_tsv(data.frame(workbook_sample = rownames(r), r),
            paste0("adult_workbook_salmon_",group,"_fingerprint_correlations"))
  j <- fp$old_best
  independent[[group]] <- data.frame(
    condition = group, workbook_sample = names(x), top_accession = names(y)[j],
    expected_accession = matched$accession, n_genes = fp$n,
    correlation = r[cbind(seq_along(j),j)],
    second_best = apply(r,1,function(x) sort(x,decreasing = TRUE)[2]),
    mutual_best = fp$new_best[j] == seq_along(j), matches_known = matched$accession == names(y)[j])
}
adult_confirmation <- bind_rows(independent)
print(adult_confirmation)
write_tsv(adult_confirmation,"adult_workbook_salmon_library_matches")

# 11c.4  Retain the failed Y-median criterion and its replacement
# Some female libraries have ambiguous transcript assignments to Y genes.
# Eif2s3y and Ddx3y agree better with Xist. The final QC requires both
# Y markers and the opposing Xist pattern. Leave ambiguous cases explicit.
sex_checks <- list()
for (age in c("p12","adult")) {
  m <- filter(metadata, stage == age)
  genes <- read_table(paste0("salmon_", age, "_unadjusted_normalized_counts.tsv"), rna)
  ids <- symbols$gene_id[match(c(y_markers,"Xist"), symbols$gene_symbol)]
  stopifnot(setequal(m$accession, names(genes)[-1L]), all(ids %in% genes$gene_id))
  markers <- t(as.matrix(genes[match(ids, genes$gene_id), m$accession]))
  colnames(markers) <- c(y_markers,"Xist")
  median_y <- apply(markers[,y_markers], 1, median)
  initial <- ifelse(median_y >= 20, "male","female")
  final <- case_when(
    pmin(markers[,"Eif2s3y"],markers[,"Ddx3y"]) >= 20 & markers[,"Xist"] < 1000 ~ "male",
    pmax(markers[,"Eif2s3y"],markers[,"Ddx3y"]) < 20 & markers[,"Xist"] >= 1000 ~ "female",
    TRUE ~ "ambiguous")
  sex_checks[[age]] <- data.frame(m[c("accession","public_name","stage")],
    metadata_sex = m$sex, rna_inferred_sex = final, initial_Y_median_class = initial,
    initial_Y_median_concordant = m$sex == initial, median_Y_threshold = 20,
    median_Y_normalized_count = median_y, Xist_normalized_count = markers[,"Xist"],
    sex_concordant = m$sex == final, markers[,y_markers])
}
sex_check <- bind_rows(sex_checks)
print(sex_check[!sex_check$initial_Y_median_concordant | !sex_check$sex_concordant, ])
write_tsv(sex_check,"public_salmon_rna_sex_checks")
