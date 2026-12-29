# Rscript verification/contacts/check_66k5.R
# Reassemble the chromosome arrays independently against the complete
# paired table. Exact on coordinates, IDs, numeric measurements, signs,
# decision counts, permutation numerators and denominators. Summaries
# allow 1e-12 absolute plus 5.1e-9 relative for 9-digit output.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
matches <- readRDS(file.path(out,"motif_matched_pairs.rds"))
measured <- rbindlist(lapply(paste0("chr",1:19),function(ch) {
    x <- readRDS(file.path("66_noncg/motifs",paste0(ch,"_observations.rds")))
    x[, `:=`(chr = ch,local_id = .I-1L)]
    x
}))
checks <- list(
    check_columns(matches,read_parquet(file.path(old,"motif_matched_pairs.parquet")),"all pairs"),
    check_columns(measured,read_parquet(file.path(old,"motif_matched_signals.parquet")),"all observations"))
keys <- list(motif_matched_contrasts.tsv = c("level","stage","mark","batch"),
    motif_matched_libraries.tsv.gz = c("level","track"),motif_matching_balance.tsv = "group",
    motif_matched_loci.tsv = c("group","stage"))
for (name in names(keys)) {
    key <- c("subset","selector",keys[[name]])
    x <- fread(file.path(out,name))
    y <- fread(file.path(old,name))
    exact <- intersect(c("n","n_low","n_high","n_greater","n_tied","n_less","n_batch_perm","n_pair_perm",
                         "df","n_ctrl","n_mut","n_chrom","max_gap_GC","median_separation"),names(y))
    r <- if ("level" %in% key) 5.1e-9 else 1e-12
    checks[[name]] <- check_columns(x,y,name,key,tolerance = 1e-12,relative = r,exact = exact)
    if (name == "motif_matched_contrasts.tsv") {
        both <- merge(x,y,by = key)
        for (label in c("ci95_low","ci95_high","diff_log2ratio")) stopifnot(identical(sign(both[[paste0(label,".x")]]),
                                        sign(both[[paste0(label,".y")]])))
        stopifnot(all(round(both$two_sided_batch_permutation.x * both$n_batch_perm.x) ==
                      round(both$two_sided_batch_permutation.y * both$n_batch_perm.y)),
                 all(round(both$two_sided_pair_swap.x * both$n_pair_perm.x) ==
                      round(both$two_sided_pair_swap.y * both$n_pair_perm.y)))
    }
}
write_comparisons(checks,"66k5.tsv")
