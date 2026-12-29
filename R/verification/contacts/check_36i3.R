# Check all documented outputs, and verify the exact choices against
# independent three-digit counts and two-library sums from chapter 33.
source("verification/contacts/architecture.R")
source("33_compartments/trajectory_measures.R")
checks <- lapply(c("switch_counts.tsv","switch_folds.tsv","switch_difference.tsv"), verify_architecture)
m <- readRDS(file.path(tables36, "switch_eligibility.rds"))
d <- m$marked[m$supported]
x <- round(as.matrix(d[, ..pc_fields]) * 1000)
corrected <- fread(file.path(tables36, "switch_folds_exact.tsv"))
for (j in seq_len(nrow(m$rotate))) {
    held <- as.integer(m$rotate[j]) + 3L * 0:3
    included <- which(rowSums(x[, setdiff(1:3, held[1L])]) > 0L &
                      rowSums(x[, setdiff(7:9, held[3L])]) < 0L)
    checks[[paste0("fold",j)]] <- check_columns(list(row = m$eligible[[j]]), list(row = included), paste("fold", j))
    direction <- x[included, held[4L]] >= x[included, held[3L]] + 201L
    labels <- d$mature[included] < 0 & d$hybrid[included] < 0
    expected <- c(mean(direction[labels]), mean(direction[!labels]))
    stopifnot(max(abs(corrected$higher[2L * j - 1:0] - expected)) < 1e-14)
}
write_comparisons(checks, "36i3.tsv")
