# Keep the same absolute 1e-9 matching criterion as the source. Check
# small p values relatively, without an absolute floor that could mask
# a missing extreme tail. Require exact row numbers and candidate counts.
source("verification/contacts/architecture.R")
source("shared/formats.R")
d <- readRDS(file.path(tables36, "s6.rds"))
stored <- read_parquet("/data2/codex/work/retained/architecture/s6.parquet")
ints <- names(stored)[2:4]
checks <- list(deposited = check_columns(d$printed, stored, "mouse S6 workbook",
    relative = 1e-15, exact = c(ints, names(stored)[7:36])))
for (file in c("boundary_audit.tsv.gz","recovered_boundaries.tsv.gz","boundary_continuity.tsv")) {
    checks[[file]] <- verify_architecture(file, absolute = 0, relative = 5.2e-11,
            exact = c(ints, "count_row_excel","locus_row_excel","candidates"))
}
diagnostic <- fread(file.path(tables36, "boundary_diagnostic.tsv"))
stopifnot(diagnostic$matching == 17L, diagnostic$same_sorted == 41028L, diagnostic$p_over == 0L,
          all(table(d$candidates) == c(41014,2,12)), max(abs(d$pearson[d$inferred] - stored[["chi-squared"]])) <= 1e-9)
examples <- fread(file.path(tables36, "s23b_examples.tsv"))
stopifnot(identical(examples$offset, c(-100000L,0L,0L,0L)),
          identical(examples$count_row_excel, c(32812L,19006L,18076L,40579L)))
write_comparisons(checks, "36j1.tsv")
