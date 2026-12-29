# Independently query each public BigWig on every matched interval, with
# the right boundary extended by one base to include the opposite strand.
# Compare both orientation values and every final inclusion against 70b.
source("verification/contacts/architecture.R")
source("70_purkinje/strand_profiles.R")
assignments <- readRDS(file.path(tables36, "purkinje_dyads.rds"))
grid <- readRDS(file.path(tables36, "grid.rds"))
files <- fread("70_purkinje/tables/track_groups.tsv")[age %in% c("p7","adult")]
root <- "/data2/codex/work/retained/development/purkinje"
pybw <- reticulate::import("pyBigWig",convert = FALSE)
np <- reticulate::import("numpy",convert = FALSE)
handles <- lapply(files$file, function(path) pybw$open(file.path(root, path)))
checks <- lapply(c("purkinje_regions.tsv","purkinje_contrasts.tsv"), verify_architecture)
for (ch in names(assignments)) {
    a <- assignments[[ch]]
    grid70 <- pc_grid(ch)
    pos <- grid70$pos[a$row]
    joint <- rep(TRUE, length(pos))
    for (k in seq_len(nrow(files))) {
        handle <- handles[[k]]
        age <- if (files$age[k] == "adult") "wt" else "p7"
        expected <- matrix(NA_real_, length(pos), 2L)
        for (id in unique(a$idx)) {
            i <- id + 1L
            lo <- max(0L, grid$start[i])
            hi <- min(grid$bases[i], grid$end[i] + 1L)
            data <- array_from_file(np$asarray(handle$intervals(ch, as.integer(lo), as.integer(hi))))
            stopifnot(all(diff(data[,1]) > 0L), all(data[,2] - data[,1] == 1L))
            selected <- which(pos >= lo & pos < hi - 1L)
            for (strand in 1:2) {
                row <- match(pos[selected] + strand - 1L, data[,1])
                expected[selected, strand] <- data[row,3]
            }
        }
        joint <- joint & complete.cases(expected)
        measured <- grid70$raw[a$row, , age, files$mark[k]]
        name <- paste(ch, files$age[k], files$mark[k])
        checks[[name]] <- check_columns(list(value = c(measured)),list(value = c(expected)), name)
    }
    checks[[ch]] <- check_columns(list(use = a$complete), list(use = joint), paste(ch, "both strands"))
    cat(ch, sum(joint), "complete CpGs\n")
}
for (handle in handles) handle$close()
write_comparisons(checks, "36h7.tsv")
