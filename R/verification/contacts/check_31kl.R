# Rscript verification/contacts/check_31kl.R
# Verify the manuscript comparison record, supplement and Hox scores.
# Exact group, count and interval membership. The twelve-significant-digit
# comparison table admits 5.01e-12 relative representation error. Full SVD
# scores may differ by 1e-9 from matrix reduction and sign normalization.
source("verification/contacts/compare.R")
folder <- "31_panels/tables"
paper <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/paper")
supp <- file.path(paper, "Supplementary")
s1 <- file.path(supp, "S1_data_quality_compartments/results")
s9 <- file.path(supp, "S9_polycomb_trans_network")
checks <- list()
x <- fread(file.path(folder, "comparisons.tsv"), na.strings = "NA")
y <- fread("../paper/comparisons.tsv", na.strings = c("", "NA"))
checks[["compared"]] <- check_columns(x, y, "all 142 comparisons", c("panel", "query", "target"),
    exact = c("hits", "n", "other_hits", "others", "archived_observed", "archived_n_query",
        "finest_hits", "finest_n", "finest_other_hits", "finest_others"),
    tolerance = 1e-13, relative = 5.01e-12)
pca <- fread(file.path(folder, "s1_pca.tsv"))
variance <- fread(file.path(folder, "s1_variance.tsv"))
variance[, `:=`(PC1_var = round(PC1_var, 1), PC2_var = round(PC2_var, 1))]
checks[["var"]] <- check_columns(variance, fread(file.path(s1, "S1_pca_variance.csv")), "variance explained", "tp")
hox <- fread(file.path(folder, "hox_tests.tsv"))
recomputed <- list()
for (tp in c("P13", "adult")) {
    d <- fread(file.path(s1, paste0("S1_pca_", tp, ".csv")))
    setnames(d, 1L, "sample")
    checks[[paste("scores", tp)]] <- check_columns(pca[age == tp], d, paste(tp, "PCA scores"), "sample", tolerance = 1e-9)
    significance <- fread(file.path(folder, paste0("s1_diff_", tp, ".tsv.gz")))
    original <- fread(file.path(s1, paste0("S1_pc1_diff_", tp, ".csv")))
    checks[[paste("PC1", tp)]] <- check_columns(significance, original, paste(tp, "displayed PC1 loci"),
        c("chrom", "start"), tolerance = 1e-12)
    published <- fread(file.path(s9, "results", paste0("hox_replicate_stats_", tp, "_public.csv")))
    calculated <- hox[timepoint == tp]
    checks[[paste("Hox", tp)]] <- check_columns(calculated, published, paste(tp, "Hox and related tests"),
        c("pair_set", "variant"), fields = c("wt_score_mean", "ko_score_mean", "log2_KO_WT", "pct_change", "t_p", "perm_p"),
        exact = "perm_p", tolerance = 1e-10)
    checks[[paste("raw", tp)]] <- check_columns(calculated[!startsWith(variant, "bg")],
        published[!startsWith(variant, "bg")], paste(tp, "Hox and developmental TF counts"),
        c("pair_set", "variant"), fields = c("wt_counts", "ko_counts"))
    path <- file.path(s9, "panels", paste0("S9_hox_replicate_test_", tp, "_public.svg"))
    svg <- xml2::xml_ns_strip(xml2::read_xml(path))
    labels <- xml2::xml_text(xml2::xml_find_all(svg, ".//text"))
    labels <- sub("^.*(log2[(]KO/WT[)]=)", "\\1", grep("perm p=", labels, value = TRUE))
    displayed <- calculated[pair_set == "HoxHox"]
    stopifnot(length(labels) == nrow(displayed))
    # Repeat the exact test using the printed four-decimal inputs alone.
    scores <- published[pair_set == "HoxHox"]
    rounded <- vapply(seq_len(nrow(scores)), function(i) {
        v <- c(jsonlite::fromJSON(scores$wt_scores[i]), jsonlite::fromJSON(scores$ko_scores[i]))
        choices <- rbind(1L, combn(2:6, 2L))
        distances <- apply(choices, 2, function(k) abs(mean(v[k]) - mean(v[-k])))
        mean(distances >= distances[1] - 1e-12)
    }, numeric(1))
    z <- data.table(age = tp, variant = displayed$variant, listed_t_p = displayed$t_p,
                    listed_perm_p = displayed$perm_p, from_rounded_scores = rounded,
                    floor = .1, svg = labels, supports_annotation = rounded == .1)
    recomputed[[tp]] <- z
}
hox_labels <- rbindlist(recomputed)
fwrite(hox_labels, "verification/contacts/31l_hox_labels.tsv", sep = "\t")
checks[["hox labels"]] <- check_columns(hox_labels, fread("../reviews/paper_supplement/hox_labels.tsv"),
    "six original Hox labels", c("age", "variant"),
    fields = c("listed_t_p", "listed_perm_p", "from_rounded_scores", "floor", "svg"), tolerance = 1e-12)
write_comparisons(checks, "31kl_paper_and_supplement.tsv")
