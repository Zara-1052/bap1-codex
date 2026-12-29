# 31_panels/section_31m_artwork.R
# Which comparisons were displayed in the September document and December reference panels?
# Unit  one dot at a labelled table position, with a colour, area and background
# Inputs  frozen vector panels, original document, historical query/target coordinates
# Outputs  tables/{svg_cells,july,september_2H,signs,validation}.tsv
# Working directory  research/R. Rscript 31_panels/section_31m_artwork.R

source("31_panels/spatial.R")
source("shared/precision.R")
library(xml2)
folder <- "31_panels/tables"
snapshots <- "../paper/sources"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
document <- file.path(lab, "hic/cool/paper/Figures.docx")
july <- file.path(lab, "workdir/overlap/runs/260720_Fig1_HM_in_structure")
mask <- read_autosomes(file.path(snapshots, "mm10_permutation_mask.bed"))
panels <- c("1C" = "F1C_overlap_enrichment", "2E" = "F2E_overlap_enrichment", S1F = "S1_overlap_cmpt_P13")
size_scale <- c("1C" = 3.2, "2E" = 2.6, S1F = 9)
size_offset <- c("1C" = 4, "2E" = 4, S1F = 40)

# 31m.1  Decode a historical vector panel ----------------------------------
# The generator used a 256-level red-blue palette. Clipping a signed log2
# odds ratio to [-3,3] determines the discrete colour index.
panel_colour <- function(effect) {
    palette <- rev(RColorBrewer::brewer.pal(11, "RdBu"))
    index <- pmin(255L, pmax(0L, floor(256 * ((effect + 3) / 6))))
    channels <- col2rgb(palette)
    rgb_values <- t(apply(channels, 1, function(x) approx(0:10 / 10, x, xout = index / 255)$y))
    tolower(rgb(round(rgb_values[1, ]), round(rgb_values[2, ]), round(rgb_values[3, ]), maxColorValue = 255))
}
fill_colour <- function(styles) sub("^.*fill: (#[0-9a-f]{6}).*$", "\\1", styles)
cell_centers <- function(paths) {
    v <- xml_attr(paths, "d")
    xy <- regmatches(v, gregexpr("[-.0-9]+", v))
    t(vapply(xy, function(z) {
        stopifnot(length(z) == 8L)
        colMeans(matrix(as.numeric(z), ncol = 2L, byrow = TRUE))
    }, numeric(2)))
}
read_panel <- function(id) {
    prefix <- file.path(snapshots, panels[[id]])
    rows <- fread(paste0(prefix, ".csv"))
    xml <- xml_ns_strip(read_xml(paste0(prefix, ".svg")))
    axes <- xml_find_first(xml, ".//g[@id='axes_1']")
    if (id == "S1F") {
        xlabels <- xml_text(xml_find_all(axes, ".//g[@id='matplotlib.axis_1']//text"))
        ylabels <- xml_text(xml_find_all(axes, ".//g[@id='matplotlib.axis_2']//text"))
        marks <- xml_find_all(axes, "./g[starts-with(@id, 'PathCollection_')]//use")
        patches <- xml_find_all(axes, "./g/path[@style='fill: #f7d9d9']")
        expected_background <- "#f7d9d9"
        rows[, `:=`(col = query, row = region, target = region, block = "early")]
    } else {
        text <- xml_text(xml_find_all(axes, ".//text"))
        nr <- rows[block == "marks", uniqueN(row)]
        xlabels <- head(text, -nr)
        ylabels <- c(tail(text, nr), xml_text(xml_find_all(xml, ".//g[@id='axes_2']//text")))
        marks <- xml_find_all(xml, ".//g[starts-with(@id, 'PathCollection_')]//use")
        patches <- xml_find_all(xml, ".//g[starts-with(@id, 'patch_')]/path[@clip-path and contains(@style,'stroke-width: 0.6')]")
        expected_background <- "#f4c7c9"
    }
    radii <- xml_find_all(xml, ".//path[@id and starts-with(@d, 'M 0 ')]")
    radius <- setNames(as.numeric(sub("^M 0 ([-.0-9]+) .*$", "\\1", xml_attr(radii, "d"))), xml_attr(radii, "id"))
    dots <- data.table(x = as.numeric(xml_attr(marks, "x")), y = as.numeric(xml_attr(marks, "y")),
        svg_dot = fill_colour(xml_attr(marks, "style")),
        svg_radius_pt = unname(radius[sub("^#", "", xml_attr(marks, "href"))]))
    dots[, col := xlabels[match(x, sort(unique(x)))]]
    dots[, row := ylabels[match(y, sort(unique(y)))]]
    stopifnot(nrow(dots) == nrow(rows), !anyDuplicated(dots, by = c("row", "col")))
    centers <- cell_centers(patches)
    fills <- fill_colour(xml_attr(patches, "style"))
    dots[, svg_background := vapply(seq_len(nrow(dots)), function(i) {
        match <- which(pmax(abs(centers[, 1] - dots$x[i]), abs(centers[, 2] - dots$y[i])) < 2e-6)
        if (!length(match) && id == "S1F") return("#ffffff")
        stopifnot(length(match) == 1L)
        fills[match]
    }, character(1))]
    cells <- merge(rows, dots, by = c("row", "col"), all = TRUE)
    if (nrow(cells) != nrow(rows) || anyNA(cells$svg_radius_pt)) {
        print(cells[is.na(svg_radius_pt)][1]); stop("Unmatched SVG / figure label for ", id)
    }
    cells[, panel := id]
    cells[, percent := 100 * observed / n_query]
    cells[, expected_radius := sqrt(size_offset[[id]] + size_scale[[id]] * percent) / 2]
    cells[, expected_colour := panel_colour(log2OR)]
    cells[, pink := svg_background == expected_background]
    cells
}
art <- rbindlist(lapply(names(panels), read_panel), fill = TRUE)
print(art[, .(dots = .N, pink_cells = sum(pink), colour_disagreements = sum(expected_colour != svg_dot),
    radius_error = max(abs(svg_radius_pt - expected_radius))), by = panel])
write_precise(art, file.path(folder, "svg_cells.tsv"))

# 31m.2  Reconstruct July counts and base effects from the retained BEDs -----
# The July combined mark CSV was removed. The review kept its simulation
# means, SDs and adjusted probabilities. Recalculate the prefix expectation
# and the actual counts independently using the July query and target sets.
from_july <- function(stem) unmasked(read_autosomes(file.path(july, "beds", paste0(stem, ".bed"))), mask)
space <- merge_bed(from_july("HM_space_consensus"))
prior <- fread("../reviews/paper_versions/july.tsv")[, .(query, target, mean_perm, sd_perm, padj)]
july_records <- list()
for (i in seq_len(nrow(prior))) {
    cell <- prior[i]
    q <- from_july(cell$query)
    y <- from_july(cell$target)
    observed <- sum(hits(q, y))
    mu <- sum(prefix_probability(space, y, q$end - q$start))
    base <- base_effect(space, q, y)
    july_records[[i]] <- cbind(cell, data.table(query_n = nrow(q), observed, prefix_mean = mu,
        difference_in_MC_SE = (cell$mean_perm - mu) * 100 / cell$sd_perm,
        discordant_z = base$log2OR * (observed - cell$mean_perm) < 0, log2OR = base$log2OR))
}
july_effects <- rbindlist(july_records)
write_precise(july_effects, file.path(folder, "july.tsv"))

# 31m.3  Read the September embedded figure independently ---------------------
# The document embeds Illustrator PDFs inside the EMF records. Poppler
# rasterizes the original for sampling. A centre gives the colour rank
# and a corner gives the presence of non-significance shading.
read_embedded_pdf <- function(number) {
    name <- paste0("word/media/image", number, ".emf")
    meta <- unzip(document, list = TRUE)
    stream <- unz(document, name, open = "rb")
    on.exit(close(stream))
    data <- readBin(stream, "raw", n = meta$Length[match(name, meta$Name)])
    first <- grepRaw("%PDF", data, fixed = TRUE)[1]
    last <- tail(grepRaw("%%EOF", data, all = TRUE, fixed = TRUE), 1) + 4L
    pdf <- data[first:last]
    cat("Embedded PDF", number, length(pdf), digest::digest(pdf, algo = "sha256", serialize = FALSE), "\n")
    path <- file.path(tempdir(), paste0("image", number, ".pdf"))
    writeBin(pdf, path)
    path
}
one <- read_embedded_pdf(1L)
two <- read_embedded_pdf(2L)
render <- file.path(tempdir(), "grid")
stopifnot(system2("pdftoppm", c("-scale-to", "3200", "-singlefile", "-png", shQuote(two), shQuote(render))) == 0L)
pixels <- png::readPNG(paste0(render, ".png"))
stopifnot(all(dim(pixels)[1:2] == c(3200, 2490)))
row_labels <- c(as.vector(outer(c("_up", "_down"), c("DEG", "ATAC", "K27ac", "K27me3", "K119ub"),
                                function(a, b) paste0(b, a))), "A_cmpt", "B_cmpt", "PC1_up", "PC1_down")
column_labels <- c("loops_up", "loops_down", "loops_invariant")
y_positions <- c(1697, 1798, 1900, 2002, 2103, 2205, 2307, 2409, 2510, 2612, 2744, 2845, 2947, 3049)
x_positions <- c(1137, 1238, 1340)
points <- list()
for (i in seq_along(y_positions)) for (j in seq_along(x_positions)) {
    xy <- function(offset) round(pixels[y_positions[i] + offset + 1L, x_positions[j] + offset + 1L, 1:3] * 255)
    corner <- xy(8L)
    center <- xy(51L)
    stopifnot(all(corner == c(244, 204, 204)) || all(corner == 255))
    query <- if (i <= 10L) row_labels[i] else column_labels[j]
    target <- if (i <= 10L) column_labels[j] else row_labels[i]
    points[[paste(i, j)]] <- data.table(query, target, old_pink = corner[1] == 244, red_minus_blue = center[1] - center[3])
}
metadata <- list(july_effects[, .(query, target, july_log2OR = log2OR, july_padj = padj)])
for (set in c("Fig1_DEG_in_structure", "Fig1_loop_in_cmpt")) {
    d <- fread(file.path(july, set, paste0(set, "_combined_results.csv")))
    metadata[[set]] <- d[, .(query = QuerySet, target = TargetSet, july_log2OR = log2OR, july_padj = padj)]
}
history <- merge(rbindlist(points), rbindlist(metadata), by = c("query", "target"), all.x = TRUE)
history <- merge(history, art[panel == "2E", .(query, target, padj, log2OR)], by = c("query", "target"))
stopifnot(!anyNA(history), nrow(history) == 42L)
print(history[, .(pink = sum(old_pink), July = sum((july_padj >= .05) == old_pink),
    December = sum((padj >= .05) == old_pink), colour_July = cor(red_minus_blue, july_log2OR, method = "spearman"),
    colour_December = cor(red_minus_blue, log2OR, method = "spearman"))])
write_precise(history, file.path(folder, "september_2H.tsv"))

# 31m.4  Separate sign disagreement from changes in the comparison unit ------
adult <- fread(file.path(folder, "adult_estimates.tsv"))
prior_loop <- art[panel == "2E" & engine == "spatial", .(query, target, archived_z = z, log2OR_svg = log2OR)]
retested <- merge(prior_loop, adult[, .(query, target, log2OR_new = log2OR)], by = c("query", "target"))
retested[, discordant_z := archived_z * log2OR_svg < 0]
retested[, changed_in_replacement := log2OR_new * log2OR_svg < 0]
print(retested[, .(direction = sum(discordant_z), population = sum(changed_in_replacement),
                   both = sum(discordant_z & changed_in_replacement))])
write_precise(retested, file.path(folder, "signs.tsv"))
source_validation <- fread(file.path(snapshots, "permTest_validation.csv"))
predictions <- fread(file.path(folder, "spatial_loops.tsv"))
null <- fread(file.path(snapshots, "HM_in_loops_fullpeak_combined.csv"))
v <- merge(source_validation, predictions, by.x = c("QuerySet", "TargetSet"), by.y = c("query", "target"))
v <- merge(v, null[, .(QuerySet, TargetSet, archived_mean = null_mean)], by = c("QuerySet", "TargetSet"))
validation <- v[, .(query = QuerySet, target = TargetSet, observed, perm_mean, perm_sd, prefix_mean,
                    difference_in_MC_SE = (perm_mean - prefix_mean) * 100 / perm_sd, archived_mean)]
write_precise(validation, file.path(folder, "validation.tsv"))
cat("Saved cell-level artwork and version diagnostics under", folder, "\n")
