# Confirm that replacing the originally supplied regional file leaves
# every state variable and all downstream model inputs unchanged.
source("verification/contacts/compare.R")
out <- "38_gene_contacts/tables"
first <- "verification/contacts/38d1_supplied"
results <- list()
for (file in c("states.rds","chromatin_replicates.rds","transcript_assignments.tsv.gz","state_support.tsv")) {
    read_table <- if (endsWith(file, ".rds")) readRDS else fread
    x <- read_table(file.path(out, file))
    y <- read_table(file.path(first, file))
    results[[file]] <- check_columns(x, y, file)
}
write_comparisons(results, "38d1_connection.tsv")
