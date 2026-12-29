# Rscript verification/contacts/check_33c3.R
# Recover the original axes, every plotted curve, all medians, quartiles,
# counts and coordinates. Six decimal SVG coordinates and interpolation
# from six-decimal frame endpoints allow 2e-6 printer points per dimension.
source("verification/contacts/compare.R")
library(xml2)
root <- "33_compartments/tables"
panel <- fread(file.path(root, "direction_plot_stats.tsv"))[version == "corrected"][order(x)]
curve <- fread(file.path(root, "direction_plot_density.tsv"))[version == "corrected"]
doc <- read_xml("../investigations/contacts/figures/panel_G_corrected.svg")
element <- function(id) xml_find_first(doc, paste0("//*[@id='", id, "']"))
vertices <- function(id) {
    path <- xml_attr(xml_find_first(element(id), ".//*[local-name()='path']"), "d")
    matrix(scan(text = gsub("[MLz]", " ", path), quiet = TRUE), ncol = 2L, byrow = TRUE)
}
frame <- vertices("patch_2")
x_point <- function(x) min(frame[, 1]) + diff(range(frame[, 1])) * (x + .56) / 3.92
y_point <- function(y) max(frame[, 2]) - diff(range(frame[, 2])) * (y + 1.63) / 3.92
tests <- list()
for (i in 1:4) {
    values <- curve[x == panel$x[i]]
    shape <- vertices(paste0("FillBetweenPolyCollection_", i))
    points <- shape[c(2:101,103:202), ]
    stopifnot(nrow(shape) == 202L, nrow(values) == 200L)
    label <- xml_text(xml_find_first(element(paste0("text_", i + 11L)), ".//*[local-name()='text']"))
    stopifnot(as.integer(gsub(",", "", label)) == panel$bins[i])
    marker <- xml_find_first(element(paste0("PathCollection_", i)), ".//*[local-name()='use']")
    summary_xy <- rbind(vertices(paste0("line2d_", i + 11L)),
                        as.numeric(c(xml_attr(marker, "x"), xml_attr(marker, "y"))))
    reference <- as.data.table(rbind(points, summary_xy))
    raw <- data.table(V1 = x_point(c(values$position, rep(panel$x[i], 3L))),
                      V2 = y_point(c(values$pc1, panel$lower[i], panel$upper[i], panel$center[i])))
    tests[[i]] <- check_columns(raw, reference, paste(panel$timepoint[i], panel$group[i]), tolerance = 2e-6)
}
write_comparisons(tests, "33c3_plot.tsv")
