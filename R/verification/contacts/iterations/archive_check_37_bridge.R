# Rscript verification/contacts/check_37_bridge.R
# Reconcile the independent 37e decompositions with all affected 19d
# source-bin inputs, retaining both versions of the cell-level denominator.
source("verification/contacts/compare.R")
root <- "verification/contacts"
fields <- c("study","sample","gene","gid","chrom","start","end","target")
read <- function(file) fread(file.path(root, file))
x <- read("37_to_19.tsv")
y <- rbindlist(lapply(c("lab100","lab25","public_unmasked"), function(study) read(paste0("37_products_", study, ".tsv"))))
stopifnot(!anyDuplicated(x, by = fields), !anyDuplicated(y, by = fields), nrow(x) == nrow(y))
both <- merge(x, y, by = fields, all = TRUE)
stopifnot(nrow(both) == 98L, all(both$current_exact), all(both$prior_exact),
          all(both$block_current_error == 0), all(both$block_prior_error == 0),
          all(both$observed_shift == 0), all(both$stage2_conditional_shift == 0),
          all(both$stage1_block_shift == both$conditional_shift),
          all(both$dot_product_only + both$paired_total_only == both$expected_shift))
totals <- both[, .(rows = .N, samples = uniqueN(sample), current_matches = sum(current_exact), former_matches = sum(prior_exact),
              observed = max(abs(observed_shift)), conditional = max(abs(conditional_shift)),
              expected = max(abs(expected_shift)), block_to_conditional = max(abs(stage1_block_shift)),
              block_to_expected = max(abs(paired_total_only)), final_expected_kernel = max(abs(dot_product_only))),
              by = .(study, gene, gid, target)]
print(totals)
write_precise(totals, file.path(root, "37_bridge.tsv"))
cat("Saved exact replays of the affected 37e inputs to chapter 19\n")
