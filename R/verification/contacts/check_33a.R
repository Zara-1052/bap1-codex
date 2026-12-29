# Rscript verification/contacts/check_33a.R
# Check every original 25 kb coordinate, cleaning, membership and decision.
# Only aggregated peak means may differ due to input and summation precision.
source("verification/contacts/compare.R")
source("shared/formats.R")
path <- "33_compartments/tables"
bins <- readRDS(file.path(path, "pc1_bins.rds"))
prior <- read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet")
discrete <- names(bins)[!grepl("_(fold|ctrl)$", names(bins))]
discrete <- c(discrete, "P13_ctrl", "adult_ctrl")
stopifnot(!anyDuplicated(bins, by = c("chrom", "start", "end")))
checks <- list(all = check_columns(bins, prior, "joint PC1 bins", exact = discrete,
                                  tolerance = 1e-13, relative = 1e-14))
file <- "original_flip_bins.tsv.gz"
checks$original <- check_columns(fread(file.path(path, file)), fread(file.path("../investigations/contacts/results", file)),
             "historical marked switches", keys = c("chrom", "start", "end"), tolerance = 1e-12, relative = 5e-10,
             exact = c("b100", "ntss", grep("_bp$|_n$", names(bins), value = TRUE)))
source_files <- fread("../investigations/contacts/results/development_files.tsv")
source_files[, available := file.exists(path)]
source_files[, now := vapply(path, function(f) if (file.exists(f)) digest::digest(file = f, algo = "sha256") else "", "")]
source_files[, equal := sha256 == now]
fwrite(source_files, "verification/contacts/33a_sources.tsv", sep = "\t")
print(source_files[equal == FALSE, .(path, available)])
write_comparisons(checks, "33a.tsv")
