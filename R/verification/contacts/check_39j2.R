source("verification/contacts/synthesis_contact_checks.R")
source("39_contact_reviews/library_preferences.R")
tests <- list(contact_review("loop_blocks.tsv.gz",c("sample","selection","panel","scheme","chrom"),
                             original = "data", tolerance = 1e-8, relative = 1e-8))
all <- rbindlist(lapply(review_samples, function(id) {
     fread(file.path(output,"panel_blocks",paste0(id,"_blocks.tsv.gz")))[band == "short" &
       panel %in% c("hub","ordinary","hub_joint","ac_top"), .(sample,chrom = chr_a,scheme,panel,
                        observed,uniform,conditional,n_pairs)]
}))
measured <- fread(file.path(output,"short_counts.tsv.gz"))
keys <- c("sample","chrom","scheme","panel")
tests$direct <- check_columns(measured, all, "5 kb versus 25 kb", keys, tolerance = 1e-8,
                              relative = 1e-8, exact = "n_pairs")
tests$raw <- check_columns(measured[scheme == "raw"],all[scheme == "raw"],"raw 5 kb counts", keys, fields = "observed")
write_comparisons(tests,"39j2.tsv")
