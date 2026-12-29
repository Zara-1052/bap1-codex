# Rscript verification/contacts/check_38bc.R
# Exact keys, raw memberships, per-CpG aggregation and retained row order.
# Weight correlations are printed to 13 significant digits in the archive.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
prior <- "../investigations/gene_contacts/results"
work <- Sys.getenv("WORK", "/data2/codex/work")
checks <- list()
checks$maps <- check_columns(fread(file.path(out, "maps.tsv")), fread(file.path(prior, "maps.tsv")),
    "map quality", "sample", tolerance = 5e-13, exact = c("all", "eligible"))
base <- readRDS(file.path(out, "map_support.rds"))
source_bins <- read_parquet(file.path(work, "retained/contacts/bins.parquet"), c("chrom", "start", "end", "clean"))
checks$original <- check_columns(base[, .(chrom, start, end, clean = original)], source_bins, "original bins",
    c("chrom", "start"))
checks$counts <- check_columns(fread(file.path(out, "grid_coverage.tsv")), fread(file.path(prior, "coverage.tsv")),
    "opportunities", "chrom", c("bins", "contacts", "tested", "seen", "triples", "genes"))
t <- readRDS(file.path(out, "opportunities.rds"))
t0 <- read_parquet(file.path(prior, "triples.parquet"), names(t))
checks$triples <- check_columns(t, t0, "partners in order")
grid <- readRDS(file.path(out, "grid.rds"))
ref <- read_parquet(file.path(prior, "grid.parquet"))
checks$grid <- check_columns(grid, ref, "grid in order")
if (any(checks$grid$failures)) {
    where <- which(as.matrix(grid[, ..fields]) != as.matrix(ref[, fields]), arr.ind = TRUE)
    d <- grid[where[,1], .(chrom, start, gene, n)]
    d[, field := fields[where[,2]]]
    d[, r := as.matrix(grid[, ..fields])[where]]
    d[, previous := as.matrix(ref[, fields])[where]]
    write_precise(d, "verification/contacts/38c_initial_differences.tsv.gz")
}
write_comparisons(checks, "38bc_grid.tsv")
