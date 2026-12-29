# Rscript verification/dna/equivalence.R
source("verification/core/compare.R")
out <- "09_endpoint_effects/tables"
ref <- "../reviews/final/coordinates"
old <- "../investigations/counts/results"
x <- read_tsv(file.path(out,"gene_equivalence.tsv.gz"))
z <- read_tsv(file.path(ref,"gene_equivalence.tsv.gz"))
# Same test family and moderation method. Probability tails can lose
# precision when subtracting from one, so use a 1e-9 absolute bound.
# Check all classifications and gene memberships independently.
prob <- grep("^(inside|above|below)_", names(x), value = TRUE)
stopifnot(all(vapply(prob, function(k) identical(x[[k]] < .05,z[[k]] < .05), TRUE)))
a <- read_tsv(file.path(out, "historical_total.tsv.gz"))
prior <- read_tsv("08_pool_models/tables/genes_sex_batch_equivalence.tsv.gz")
stopifnot(identical(a$source_idx, x$source_idx), identical(a$source_idx, prior$source_idx),
          identical(x$original_joint, prior$edge_opposed))
for (k in prob) {
  q <- prior[[paste0("total_", sub("_", "_q_", k))]]
  stopifnot(max(abs(a[[k]] - q)) < 1e-7, identical(a[[k]] < .05, q < .05))
}
members <- data.frame(gene_id = x$gene_id, source_idx = x$source_idx,
  original = x$original_joint & a$inside_1 < .05, restored = x$new_joint & x$inside_1 < .05)
print(table(members$original,members$restored))
data.table::fwrite(members[members$original | members$restored, ], "verification/dna/inside_one.tsv", sep = "\t")
checks <- list(compare_tables(x,z,"genes", "source_idx", c(prob,"mc_delta","hmc_delta","modc_delta","delta"),
                              1e-9,1e-10),
  compare_tables(file.path(out,"equivalence.tsv"), file.path(ref,"equivalence.tsv"),
                 "equivalence", c("version","margin")))
# The original plot tables were rounded to 10 significant figures.
for (version in c("restored","historical")) {
  dir <- if (version == "restored") out else "09_endpoint_effects/historical"
  source <- if (version == "restored") ref else old
  checks[[paste0(version,"_plot")]] <- compare_tables(file.path(dir,"plot_peaks.tsv"),
    file.path(source,"plot_peaks.tsv"),paste0(version,"_peaks"), c("group","mark"),
    c("median","mean","q10","q90","F1","F2","M1","M2"),1e-10,6e-10)
  checks[[paste0(version,"_bins")]] <- compare_tables(file.path(dir,"plot_gene_counts.tsv"),
    file.path(source,"plot_gene_counts.tsv"),paste0(version,"_bins"))
}
for (name in c("tested_genes","tested_peaks","gene_consequences","peak_consequences")) {
  f <- paste0(name, ".tsv")
  keys <- switch(name, tested_genes = "source_idx", tested_peaks = "source_idx", gene_consequences = "panel",
                 peak_consequences = c("label","mark","direction"))
  fields <- if (name == "peak_consequences") c("OR","lo","hi","diff","diff_lo","diff_hi") else character()
  checks[[name]] <- compare_tables(file.path("05_support/tables", f),
    file.path("../investigations/evoc_support/results", f), name, keys, fields, 1e-10, 1e-10)
}
save_comparison(do.call(rbind,checks), "verification/dna/equivalence.tsv")
