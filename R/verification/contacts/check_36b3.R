# Require exact C parser agreement on complete rows and all triangle cells
# from the archived prefix. Check the first complete profile independently
# against the final stored per-nucleus scores. Never use the second partial
# cell as a test of the whole-cell result.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "36_architecture/tables/pairs_prefix"
work <- "/data2/codex/work"
r <- file.path(work, "retained/architecture")
reticulate::source_python("verification/contacts/parse_prefix.py")
old <- run("../investigations/architecture/code", work)
actual <- fread(file.path(out, "depth.tsv"))
checks <- list()
stopifnot(identical(actual$id, names(old)))
for (i in seq_len(nrow(actual))) {
    id <- actual$id[i]
    x <- readRDS(file.path(out, paste0(id, ".rds")))
    ref <- old[[id]]
    stopifnot(ref$complete == actual$complete[i])
    checks[[id]] <- check_columns(list(count = x$count, sum = x$sum),
        list(count = c(ref$count), sum = c(ref$sum)), paste(id, "endpoints"))
    checks[[paste0(id,"packed")]] <- check_columns(list(count = x$packed),
        list(count = c(ref$packed)), paste(id, "all cells"))
    checks[[paste0(id,"depth")]] <- check_columns(list(count = c(as.numeric(x$depth))),
        list(count = c(ref$depth)), paste(id, "five totals"))
    if (actual$complete[i]) {
        z <- read_npz(file.path(r, "calculated.npz"))
        checks[["complete"]] <- check_columns(list(value = x$color),
               list(value = z$colors[match(id, z$ids), ]), "first complete, final file")
    }
}
write_comparisons(checks, "36b3.tsv")
