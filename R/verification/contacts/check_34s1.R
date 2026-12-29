# Rscript verification/contacts/check_34s1.R
# Compare every eligible gene, residual covariance sign and bootstrap
# decision. Allow 1e-9 absolute for independently computed weighted SVD
# projections plus the ten-digit text boundary. Reconstruct all gates
# from the original coordinate-level inputs.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
checks <- list(records = check_axis_table("within_gene.tsv",c("cohort","control","predictor","outcome"),
            exact = c("genes","chrom_positive","positive_gene_covariance","nonzero_genes_5bins"),
            signs = c("r","slope","chrom_low","chrom_high")),
    genes = check_axis_table("within_gene_values.tsv.gz",c("cohort","predictor","outcome","gene"),
                             signs = "covariance"))
rna <- as.data.table(read_parquet(file.path(axis_retained,"rna25.parquet")))
if (is.list(rna$single)) rna[, single := vapply(single,function(x) if (length(x)) as.character(x) else NA_character_,"")]
a <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet")))[ncg >= 10L]
b <- as.data.table(read_parquet(file.path(axis_retained,"atac_mask.parquet")))
z <- rna[, .(chrom,start,end,single,position,cov_count,fraction = a$adult_fraction_response,
             full_n = b$full_n, full_fraction = b$full_fraction)][!is.na(single)]
conditions <- list(all = rep(TRUE,nrow(z)),outside_ATAC = z$full_n >= 10,
        high_RNA = z$cov_count >= 500,middle = z$position %between% c(.15,.85))
new <- readRDS(file.path(axis_tables,"within_gene_membership.rds"))
for (label in names(conditions)) {
    defined <- is.finite(if (label == "outside_ATAC") z$full_fraction else z$fraction)
    counts <- table(z$single[defined & conditions[[label]]])
    size <- as.integer(counts[z$single])
    size[is.na(size)] <- 0L
    members <- data.table(z[,.(chrom,start,end,single,position)],coverage = conditions[[label]],defined,measured = size,
                           eligible = defined & conditions[[label]] & size >= 3L)
    checks[[label]] <- check_columns(new[[label]],members,label)
}
write_comparisons(checks,"34s1.tsv")
