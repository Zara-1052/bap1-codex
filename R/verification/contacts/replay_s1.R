# Rscript verification/contacts/replay_s1.R
# Reproduce the original NameError only in a private scratch copy, then apply
# the documented one-line fix independently of section 31l. No shared writes.
source("verification/contacts/compare.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
paper <- file.path(lab, "hic/cool/paper")
python <- Sys.getenv("BAP1_PYTHON", "/data2/codex/work/environments/astra/bin/python")
original <- "../paper/sources/stage_s1_data.py.txt"
imports <- c(file.path(paper, "Figure1_domain_remodeling/scripts/pc1_diff_loader.py"),
             file.path(paper, "shared/artifact_mask.py"))
digests <- vapply(c(original, imports), function(f) digest::digest(file = f, algo = "sha256"), character(1))
print(digests)
stopifnot(all(digests == c("cb6cfc4061a826fdbdc116847228bd032b203fe4c1544e69d9152273415a9221",
    "10637f4b1a1a614e48e784851d576e548915a663f560712b30a1bba1b47b5452",
    "0c26beea6de85363cf5c298ee41f5f52f153201356b8167912d778a1a7a767dc")))
script <- readLines(original)
# HERE and the result directory point to this scratch copy. PAPER controls
# only the locations of the imported helpers and read-only input CSVs.
script <- sub("PAPER = HERE.parent.parent", sprintf('PAPER = Path("%s")', paper), script, fixed = TRUE)
scratch <- file.path(tempdir(), "s1_stage")
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
stage <- file.path(scratch, "stage_s1_data.py")
writeLines(script, stage)
first <- suppressWarnings(system2(python, c("-B", shQuote(stage)), stdout = TRUE, stderr = TRUE))
cat(paste(first, collapse = "\n"), "\n")
stopifnot(attr(first, "status") == 1L, any(grepl("NameError: name 'pcs' is not defined", first, fixed = TRUE)),
          !file.exists(file.path(scratch, "results/S1_overlap_cmpt_P13.csv")))
script[47] <- sub("; pcs = pca.transform(M)", "", script[47], fixed = TRUE)
patched <- append(script, "    pcs = pca.transform(M)", after = 47L)
writeLines(patched, stage)
stopifnot(system2(python, c("-B", shQuote(stage))) == 0L)
outputs <- file.path(scratch, "results")
records <- list()
for (tp in c("adult", "P13")) {
    x <- fread(file.path(outputs, paste0("S1_pca_", tp, ".csv")))
    setnames(x, 1L, "sample")
    scores <- fread("31_panels/tables/s1_pca.tsv")[age == tp]
    records[[tp]] <- check_columns(scores, x, paste(tp, "corrected score comparison"), "sample", tolerance = 1e-9)
    records[[paste(tp, "calls")]] <- check_columns(fread(paste0("31_panels/tables/s1_diff_", tp, ".tsv.gz")),
        fread(file.path(outputs, paste0("S1_pc1_diff_", tp, ".csv"))), paste(tp, "corrected PC1"),
        c("chrom", "start"), tolerance = 1e-12)
}
records[["F"]] <- check_columns(fread(file.path(outputs, "S1_overlap_cmpt_P13.csv")),
    fread("../paper/sources/S1_overlap_cmpt_P13.csv"), "corrected S1F", c("row_i", "col_j"), tolerance = 1e-12)
records[["variance"]] <- check_columns(fread(file.path(outputs, "S1_pca_variance.csv")),
    fread(file.path(paper, "Supplementary/S1_data_quality_compartments/results/S1_pca_variance.csv")),
    "corrected variance", "tp")
write_comparisons(records, "31l_repaired_stage.tsv")
