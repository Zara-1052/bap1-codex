# Rscript verification/contacts/check_34r1.R
# Compare every feature and byte represented by the 140 stored fold
# digests before fitting. The fold ID is a signed 64-bit integer.
source("verification/contacts/axis_comparison.R")
source("34_regional/rna_inputs.R")
d <- rna_inputs()
design <- readRDS(file.path(axis_tables,"rna_adjust_design.rds"))
checks <- list(fields = check_axis_table("rna_adjust_variables.tsv",NULL,tolerance = 0,relative = 0))
old <- as.data.table(read_parquet(file.path(axis_retained,"rna25.parquet")))
a <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet")))[ncg >= 10]
b <- as.data.table(read_parquet(file.path(axis_retained,"atac_mask.parquet")))
ok <- b$full_n >= 10 & is.finite(b$full_fraction)
enough <- old$cov_count >= 500 & old$wb_n >= 1
ref <- data.table(old[, ..bed_keys],all = TRUE, unmeasured = old$cov_count == 0,high_RNA = enough,
      no_coding = old$clear_coding_0,no_gene = old$clear_all_0,gene_gap100 = old$clear_all_100,
      unmeasured_gap = old$clear_all_0 & old$cov_count == 0,no_ATAC = ok,no_ATAC_high_RNA = ok & enough,
      no_ATAC_gene_gap100 = ok & old$clear_all_100,no_ATAC_unmeasured_gap = ok & old$clear_all_0 & old$cov_count == 0,
      no_ATAC_no_coding = ok & old$clear_coding_0,no_ATAC_remeasure_U = ok & b$kept_bp >= 12500L,
      marked_switches = a$both & a$flip)
checks$eligibility <- check_columns(design$eligible,ref,"eligibility")
history <- readLines("../investigations/contacts/code/history/rna_adjust-prefix.py")
wrong <- grep("other=.*near_",history,value = TRUE)
stopifnot(length(wrong) == 1L, grepl("'near_'",wrong,fixed = TRUE))
source_columns <- grep("^(te_|wb_|near_|p12_|dev_)",names(a),value = TRUE)
problems <- data.table(field = source_columns,missing = vapply(source_columns,function(k) sum(is.na(a[[k]])),0))
checks$early <- check_columns(fread(file.path(axis_tables,"rna_prefix_error.tsv")),problems,"erroneous prefix","field")
stopifnot(any(problems$missing > 0),any(grepl("^AssertionError",readLines("../investigations/contacts/logs/rna_adjust-regression.log"))))

# Rebuild the byte sequence in the original row-major order. The
# SHA256 uses the exact parameter text from the checked program.
options <- paste0("{'max_iter': 120, 'learning_rate': 0.075, 'l2_regularization': 1.0, ",
                  "'max_leaf_nodes': 20, 'min_samples_leaf': 120, 'early_stopping': False, 'random_state': 1171}")
records <- list()
for (population in c("all","no_ATAC")) {
    q <- d[design$eligible[[population]]]
    block <- as.integer(sub("^chr","",q$chrom)) %% 5L
    for (name in tree_sets) {
        x <- as.matrix(q[, design$models[[name]],with = FALSE])
        predictors <- writeBin(as.double(t(x)),raw(),size = 8L,endian = "little")
        for (outcome in c("fraction","total")) {
            target <- q[[rna_targets(population)[[outcome]]]]
            bytes <- c(predictors,writeBin(as.double(target),raw(),size = 8L,endian = "little"),
                       writeBin(block,raw(),size = 8L,endian = "little"),charToRaw(options))
            actual <- digest::digest(bytes,algo = "sha256",serialize = FALSE)
            for (fold in 0:4) {
                id <- paste(population,outcome,name,paste0("fold",fold),sep = "_")
                path <- file.path(axis_retained,"tree",paste0(id,".npz"))
                z <- read_npz(path)
                records[[id]] <- data.table(id, n = sum(block == fold),stored = length(z$prediction),
                                     actual, expected = as.character(z$digest))
            }
        }
    }
}
digests <- rbindlist(records)
fwrite(digests,"verification/contacts/34r1_digests.tsv",sep = "\t")
checks$digests <- check_columns(digests[,.(id,n,actual)],digests[,.(id,n = stored,actual = expected)],
                               "fold digests","id")
write_comparisons(checks,"34r1.tsv")
