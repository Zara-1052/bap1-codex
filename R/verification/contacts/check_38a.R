# Rscript verification/contacts/check_38a.R
# Check site order, assignment, coverage and all float32 measurements exactly.
# Keep a per-chromosome checkpoint to identify any interrupted extraction.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
reference <- "../investigations/discordance/results"
source("verification/contacts/rebuilt_references.R")
retained <- reference_directory(38)
base <- gene_table_dir
checks <- list()
checks$libraries <- check_columns(fread(file.path(base, "libraries.tsv")),
    fread("../investigations/acquisition/results/libraries.tsv"), "pool index")
mask <- fread(file.path(base, "mask.tsv.gz"))
checks$mask <- check_columns(mask, fread(file.path(reference, "mask.tsv.gz")), "full mask")
for (panel in c("genes", "peaks")) {
    original <- read_parquet(file.path(reference, paste0(panel, "_chemistry.parquet")))
    actual <- readRDS(file.path(base, paste0(panel, ".rds")))[eligible == TRUE]
    compare <- c("chrom", "start", "end", "width", "Annotation", "clean_v2", "corrected_sites")
    if (panel == "genes") compare <- c(compare, "gene_id", "name", "isolated", "call_M", "call_H", "call_T", "oppose")
    checks[[panel]] <- check_columns(actual, original, panel, "row_id", compare)
}
last <- as.integer(Sys.getenv("GENIC_CHECK_TO", "19"))
stopifnot(last %in% seq_along(autosomes))
for (ch in autosomes[seq_len(last)]) {
    original <- read_parquet(file.path(retained, paste0(ch, ".parquet")))
    actual <- read_genic(ch)
    checks[[ch]] <- check_columns(actual, original, paste("genic", ch))
    report <- fread(file.path(base, "genic", paste0(ch, ".tsv")))
    expected <- fread("../investigations/acquisition/results/tiles.tsv")[chrom == ch]
    checks[[paste("dyads", ch)]] <- check_columns(report, expected, paste("common", ch), "chrom", "dyads")
    stopifnot(report$genic == nrow(actual), report$in_gain == sum(actual$Up))
    cat(ch, nrow(actual), "observed genic CpGs, cell mismatches", sum(checks[[ch]]$failures), "\n")
    rm(original, actual)
}
file <- if (last == 19L) "38a_genic.tsv" else paste0("38a_genic_through_", last, ".tsv")
write_comparisons(checks, file.path("rebuilt",file))
