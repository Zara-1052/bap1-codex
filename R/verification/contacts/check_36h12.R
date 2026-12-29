# Require exact genomic keys, ordering, exclusions and counts in each
# matching scheme. Check every value in the released matched arm table.
source("verification/contacts/architecture.R")
files <- c("match_balance.tsv","matched.tsv.gz","matched_samples.tsv","matched_effects.tsv")
checks <- lapply(files, verify_architecture)
m <- readRDS(file.path(tables36, "matched.rds"))
s <- readRDS(file.path(tables36, "window_matches.rds"))
for (form in names(s$matches)) {
    alternatives <- s$matches[[form]]$alternatives
    chosen <- alternatives[selected == TRUE]
    stopifnot(all(chosen$eligible), !anyDuplicated(chosen$gain_idx), !anyDuplicated(chosen$loss_idx))
    selected <- which(m$pairs$form == form)
    checks[[form]] <- check_columns(chosen, m$pairs[selected], paste(form, "optimizer subset"),
                   c("gain_idx","loss_idx"), fields = c("chrom","distance"))
}
write_comparisons(checks, "36h12.tsv")
