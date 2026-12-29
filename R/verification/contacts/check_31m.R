# Rscript verification/contacts/check_31m.R
# SVG radii are exported with six decimals, so require absolute error
# < 1e-6 pt. Verify exact fill colours, labels, backgrounds, observed hits
# and all membership bits. Allow 1e-8 for summed width probabilities.
source("verification/contacts/compare.R")
folder <- "31_panels/tables"
prior <- "../reviews/paper_versions"
cells <- fread(file.path(folder, "svg_cells.tsv"), na.strings = "NA")
stopifnot(nrow(cells) == 142L, all(cells$expected_colour == cells$svg_dot),
          all(cells$pink == (cells$padj >= .05)), all(cells$pink != cells$sig),
          max(abs(cells$percent - cells$pct_in_region)) < 1e-10,
          max(abs(cells$svg_radius_pt - cells$expected_radius)) < 1e-6)
checks <- list()
fields <- c("n_query", "observed", "log2OR", "z", "padj", "svg_dot", "svg_background", "svg_radius_pt")
checks[["adult"]] <- check_columns(cells[panel != "S1F"], fread(file.path(prior, "svg_matches.tsv")),
    "each archived adult dot", c("panel", "query", "target"), fields = fields, tolerance = 1e-12,
    exact = c("n_query", "observed", "svg_radius_pt"))
checks[["S1F"]] <- check_columns(cells[panel == "S1F"], fread("../paper/sources/S1_overlap_cmpt_P13.csv"),
    "each archived early dot", c("row_i", "col_j"), tolerance = 1e-12, exact = c("n_query", "observed"))
for (f in c("september_2H.tsv", "signs.tsv", "validation.tsv", "july.tsv")) {
    exact <- c("observed", "query_n", "red_minus_blue")
    checks[[f]] <- check_columns(fread(file.path(folder, f)), fread(file.path(prior, f)),
        f, c("query", "target"), tolerance = 1e-8, exact = exact)
}
write_comparisons(checks, "31m_artwork.tsv")
