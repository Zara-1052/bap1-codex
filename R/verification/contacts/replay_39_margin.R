# Rscript verification/contacts/replay_39_margin.R
# Reproduce the first direct-ratio assertion in an isolated scratch copy.
# The full corrected estimates already have an independent R check in 39c.
source("shared/formats.R")
source("verification/contacts/compare.R")
base <- normalizePath("../reviews/synthesis_partner_check")
ref <- normalizePath("../investigations/gene_contacts/results")
root <- file.path(tempdir(), "research")
review <- file.path(root, "reviews/synthesis_partner_check")
code <- file.path(review, "code")
tables <- file.path(review, "results")
primary <- file.path(root, "investigations/gene_contacts/results")
library <- file.path(root, "investigations/acquisition/results")
for (p in c(code, tables, primary, library)) dir.create(p, recursive = TRUE)
files <- c("grid.parquet", "triples.parquet", "peak_contacts.parquet", "estimates.tsv.gz")
stopifnot(all(file.copy(file.path(ref, files), primary)),
          file.copy("../investigations/acquisition/results/libraries.tsv", library),
          file.copy(file.path(base, "code/common.py"), code),
          file.copy(file.path(base, "logs/metrics_direct.py.txt"), file.path(code, "metrics.py")),
          file.copy(file.path(base, "results/depth.tsv.gz"), tables))
python <- Sys.getenv("RETICULATE_PYTHON")
log <- tempfile("39_direct_ratio_", tmpdir = normalizePath("logs/contacts"), fileext = ".log")
status <- system2(python, c("-B", "-u", file.path(code, "metrics.py")), stdout = log, stderr = log,
                  env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "PYTHONDONTWRITEBYTECODE=1"))
details <- readLines(log)
print(tail(details))
stopifnot(status != 0, any(grepl("ref.triples==s.sum()", details, fixed = TRUE)),
          any(grepl("AssertionError", details, fixed = TRUE)))
d <- fread("39_contact_reviews/tables/margin_ties.tsv.gz")
report <- d[, .(n = .N, largest_gap = max(abs(first - ratio * second)),
                retained_direct = sum(original), retained_normalized = sum(normalized)),
            by = .(population, assay, selection, arm, ratio)]
print(report)
write_precise(report, "verification/contacts/39c_direct_ties.tsv")
cat("Original direct-ratio assertion failed as expected. See", log, "\n")
