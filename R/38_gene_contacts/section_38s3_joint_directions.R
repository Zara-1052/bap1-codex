# 38_gene_contacts/section_38s3_joint_directions.R
# In which genes do the share changes agree when the 5hmCG signs differ?
# Unit  one gene with at least ten eligible CpGs on either side of a gain
# Inputs  38l1 direct measurements and 38s1 paired gene assignments
# Outputs  tables/synthesis/{share_signs,accessible_regions}.tsv[.gz]
# Working directory  research/R
# Rscript 38_gene_contacts/section_38s3_joint_directions.R

suppressPackageStartupMessages(library(data.table))
source("38_gene_contacts/review_changes.R")
out <- file.path(gene_table_dir, "synthesis")
direct <- readRDS(file.path(gene_table_dir, "direct_regions.rds"))
membership <- fread(file.path(out, "arm_genes.tsv"))
zero_tolerance <- 1e-10

# 38s3.1  Return to both adult arms before averaging across genes ----------
# The sign screen compares the mean across all four pool contrasts.
# 38s1 separately asks which genes meet both signs in each batch.
all_sites <- same_genes(direct[test == "all"])
inside <- paired_fields(all_sites$inside)
rest <- paired_fields(all_sites$rest)
stopifnot(identical(all_sites$inside$gene, membership$gene))
change <- function(x) x[,5:8] - x[,1:4]
typed <- function(d) rowSums(d$H + d$M > 0) == 8L
defined <- typed(inside) & typed(rest)
stopifnot(identical(defined, membership$eligible))
share_change <- function(d) {
    h <- d$H[defined, ]
    s <- h + d$M[defined, ]
    # Change the share on its ratio scale, then convert the mean to points.
    100 * rowMeans(change(h / s))
}
joined <- membership[defined, .(gene, gene_id, chrom, inside_sites, rest_sites)]
joined[, H_inside := rowMeans(change(inside$H[defined, ]))]
joined[, H_rest := rowMeans(change(rest$H[defined, ]))]
joined[, F_inside := share_change(inside)]
joined[, F_rest := share_change(rest)]
# The draft used a numerical tie margin on H, and strict negativity on F.
joined[, opposed := H_inside > zero_tolerance & H_rest < -zero_tolerance]
joined[, both_shares_lower := F_inside < 0 & F_rest < 0]
print(joined[, .N, by = .(opposed, both_shares_lower)])
print(joined[opposed & both_shares_lower][1])
write_precise(joined, file.path(out, "share_signs.tsv.gz"))

# 38s3.2  Keep the same 645 genes while changing the site set --------------
# Restricting to ATAC peaks changes both the eligible genes and CpGs.
# First compare unrestricted sites in the retained genes. Then apply
# the accessibility restriction. Include the separate outside-ATAC screen.
open <- same_genes(direct[test == "ATAC"])
outside <- same_genes(direct[test == "outside_ATAC"])
i <- match(open$inside$gene, all_sites$inside$gene)
stopifnot(!anyNA(i), !anyDuplicated(i))
same <- lapply(all_sites, function(x) x[i])
region_means <- function(x, selection) {
    a <- rowMeans(change(paired_fields(x$inside)$H))
    b <- rowMeans(change(paired_fields(x$rest)$H))
    data.table(selection, gene = x$inside$gene, gene_id = x$inside$gene_id,
               inside = a, rest = b, gap = a - b)
}
changes <- rbind(region_means(all_sites, "all"), region_means(open, "ATAC"),
    region_means(outside, "outside_ATAC"), region_means(same, "same_genes"))
print(changes[, .(genes = .N, inside = mean(inside), rest = mean(rest), gap = mean(gap)), by = selection])
write_precise(changes, file.path(out, "accessible_regions.tsv.gz"))
cat("Saved all restricted and unrestricted gene means and directions in", out, "\n")
