# From research/R run   Rscript verification/rna/check_18_connection.R
source("verification/rna/check_table.R")
original <- "verification/rna/iterations/18b_supplied"
out <- "18_local_rna/tables"
x <- readRDS(file.path(out,"membership.rds"))
y <- readRDS(file.path(original,"membership.rds"))
checks <- compare_sheet(x,y,"45_to_18",key = c("early","late","row"))
# All group memberships, masks, response measurements and balancing inputs
# must be identical. Only separate track effects used as candidate labels
# can have last-bit log2 differences.
changed <- checks$field[!is.na(checks$max_abs) & checks$max_abs > 0]
print(changed)
stopifnot(all(grepl("_(d|f)$",changed)),all(x$row == y$row),identical(x$chrom,y$chrom))
for (file in c("sites.tsv","tss_sampling.tsv.gz","libraries.tsv.gz","effects.tsv.gz","effects_exact.tsv.gz",
               "summit_norm_sensitivity.tsv","per_site.tsv.gz","detection.tsv","junction_frequency.tsv")) {
  sha <- function(dir) digest::digest(file = file.path(dir,file),algo = "sha256")
  checks <- rbind(checks,compare_sheet(data.frame(hash = sha(out)),data.frame(hash = sha(original)),file))
}
write_checks(checks,"verification/rna/18_connection.tsv")
