# Rscript verification/contacts/rebuild_37_order.R
# Can the direct R analysis and its 19d consumer be checked with the
# original BLAS summation order? Recount the original pixels from 37d
# for each input to 19d. Only the specified double matrix kernel changes.
# Save separately from every native analysis output. Reference files enter
# only after saving the fresh results and per-sample digest.
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
source("verification/contacts/compare.R")
source("37_nuclear/trans_counts.R")
source("37_nuclear/trans_expected.R")
setDTthreads(1L)
root <- Sys.getenv("BAP1_37_ORDER_FOLDER","verification/contacts/network_order")
source("verification/contacts/rebuilt_references.R")
reference <- reference_directory(37)
np <- reticulate::import("numpy", convert = FALSE)
former_multiply <- function(x, y) {
    array_from_file(np$matmul(np$ascontiguousarray(x), np$ascontiguousarray(y)))
}
former_crossproduct <- function(x, y) {
    array_from_file(np$matmul(np$ascontiguousarray(x)$T, np$ascontiguousarray(y)))
}
studies <- strsplit(Sys.getenv("HIC_NUCLEAR_STUDIES", "lab100,lab25,public_unmasked,public_extended"), ",", fixed = TRUE)[[1L]]
chosen <- strsplit(Sys.getenv("HIC_NUCLEAR_SAMPLES", ""), ",", fixed = TRUE)[[1L]]
for (study in studies) {
    destination <- file.path(root, study)
    dir.create(destination, recursive = TRUE, showWarnings = FALSE)
    grid <- readRDS(file.path("37_nuclear/tables", paste0(study, "_grid.rds")))
    labels <- grid$sources$sample
    if (length(chosen)) labels <- intersect(labels, chosen)
    stopifnot(length(labels) > 0L)
    for (id in labels) {
        basis <- partner_basis(grid, id)
        raw <- grid$sources$file[match(id,grid$sources$sample)]
        if(!file.exists(raw)) stop("Run 37c before rebuilding the 25 kb map order. Missing ",raw)
        totals <- measure_contacts(grid, id, basis, block_product = former_crossproduct)
        result <- contact_tables(totals, grid, basis, product = former_multiply)
        path <- file.path(destination, id)
        bins <- paste0(path, ".rds")
        blocks <- paste0(path, "_blocks.rds")
        saveRDS(result$bins, bins)
        saveRDS(result$blocks, blocks)
        meta <- list(details = result$details, bins_sha = digest::digest(file = bins, algo = "sha256"),
                     blocks_sha = digest::digest(file = blocks, algo = "sha256"))
        jsonlite::write_json(meta, paste0(path, ".json"), pretty = TRUE, auto_unbox = TRUE, digits = NA)

        # Check 19d's complete input set exactly, with an explicit count of
        # every differing entry in other fields of the full chapter 37 table.
        prior <- file.path(reference, study, id)
        old <- as.data.table(read_parquet(paste0(prior, ".parquet")))
        b <- read_npz(paste0(prior, ".npz"))
        check <- check_columns(result$bins, old, paste(study, id), tolerance = 0)
        relevant <- c("chrom","start","end","brd4_tx_loss","etv1_tx_gain","etv1_tx_loss",
               grep("_(observed|conditional|expected)_(gene|enh)$|_observed_all$|_cis_", names(old), value = TRUE))
        check[, used_in_19d := field %in% relevant]
        for (field in c("size","raw","balanced")) {
            current <- result$blocks[[field]]
            previous <- b[[field]]
            stopifnot(identical(dim(current), dim(previous)))
            test <- check_columns(data.table(value = as.vector(current)), data.table(value = as.vector(previous)),
                                  paste(study, id, "blocks", field))
            test[, used_in_19d := FALSE]
            check <- rbind(check, test)
        }
        write_precise(check, paste0(path, "_checks.tsv"))
        print(check[, .(fields = .N, different = sum(different), largest = max(max_abs)), by = used_in_19d])
        cat("Saved", study, id, "with archival matrix arithmetic\n")
        stopifnot(sum(check[used_in_19d == TRUE, failures]) == 0)
    }
}
