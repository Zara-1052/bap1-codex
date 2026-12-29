# Rscript verification/contacts/check_39_release.R
# Preserve the review's published checks separately from the reconstruction.
# Apply its original criteria to both sets of actual numerical results.
source("verification/contacts/compare.R")
release <- function(folder, fresh) {
    maps <- fread(file.path(folder, "contact_check.tsv"))
    counts <- fread(file.path(folder, "dna_check.tsv"))
    recovered <- fread(file.path(folder, "recovered.tsv.gz"))
    exact <- fread(file.path(folder, "exact.tsv"))
    discrepancy <- if (fresh) fread("verification/contacts/39c_archived_errors.tsv")$max_abs else recovered$error
    row <- data.table(fresh, map_values = sum(maps$individual_values), map_max = max(maps$max_abs),
        dna = sum(counts$compared), dna_max = max(counts$max_difference), effects = nrow(recovered),
        error = max(discrepancy), lower_difference = max(abs(exact$lower - exact$frozen_lower)))
    print(row)
    stopifnot(row$map_values == 14971056L, row$map_max < 1.8e-6,
              row$dna == 3511632L, row$dna_max < 1e-5, row$effects == 900L,
              row$error < 6.1e-13, row$lower_difference < .0114)
    row
}
summary <- rbind(release("../reviews/synthesis_partner_check/results", FALSE),
                 release("39_contact_reviews/tables", TRUE))
write_precise(summary, "verification/contacts/39_partner_final.tsv")
cat("All checked contact and molecular comparisons meet the earlier limits\n")
