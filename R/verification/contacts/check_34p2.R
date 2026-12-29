# Rscript verification/contacts/check_34p2.R
# Compare support, all sixth-variant and mask-specific quintiles and
# every estimate under the established rank and regression criteria.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
keys <- c("chrom","start","end")
choices <- readRDS(file.path(axis_tables,"atac_mask_groups.rds"))
old <- as.data.table(read_parquet(file.path(axis_retained,"atac_mask.parquet")))
checks <- list(keys = check_columns(choices$keys,old,"mask keys",fields = keys),
    ranks = check_axis_table("atac_mask_summary.tsv",c("mask","predictor"),"sites",tolerance = 1e-12),
    corners = check_axis_table("atac_mask_corners.tsv",c("mask","U","P"),tolerance = 1e-12),
    gains = check_axis_table("atac_mask_adjusted.tsv",c("mask","model1","model2","outcome")))
pd <- reticulate::import("pandas",convert = FALSE)
fifth <- function(x) as.integer(array_from_file(pd$qcut(pd$Series(x),5L,labels = FALSE)$to_numpy())) + 1L
for (mask in names(choices$membership)) {
    label <- if (mask == "full_cleanub") "full" else mask
    count <- old[[paste0(label,"_n")]]
    share <- old[[paste0(label,"_fraction")]]
    ref <- data.table(sufficient = count >= 10, defined = is.finite(share), n = count)
    ref[, eligible := sufficient & defined]
    u <- old$adult_ub_response
    if (mask == "full_cleanub") {
        ref[, eligible := eligible & old$kept_bp >= 12500L]
        u <- old$ub_outside
    }
    index <- which(ref$eligible)
    ref[index, uq := fifth(u[index])]
    ref[index, pq := fifth(old$adult_change[index])]
    checks[[mask]] <- check_columns(choices$membership[[mask]],ref,mask)
}
write_comparisons(checks,"34p2.tsv")
