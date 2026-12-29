# 30_loops/section_30c2_identity.R
# Do the raw and VC-normalized measurements retain sample-specific variation?
# Unit  two library labels compared across all candidate windows at one age and width
# Inputs  30a VC intensities and 30c raw counts on the same 3 by 3 grid
# Outputs  tables/identity.tsv and figures/identity.pdf
# Working directory  research/R. Rscript 30_loops/section_30c2_identity.R

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
setDTthreads(1L)
output <- "30_loops/tables"
figure <- "30_loops/figures/identity.pdf"
samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
central <- paste0("central_", samples)
vc <- fread("30_loops/historical/vc_windows.tsv.gz")

# 30c.4  Remove the genotype-specific mean for each window ------------------
# The correlation then measures agreement on how a library deviates from
# its own group. Coverage balancing can also alter these deviations.
within_group <- function(counts) {
    z <- log1p(counts)
    z[, 1:3] <- z[, 1:3] - rowMeans(z[, 1:3])
    z[, 4:6] <- z[, 4:6] - rowMeans(z[, 4:6])
    sweep(z, 2, colMeans(z), "-")
}
compare_libraries <- function(tp, width) {
    raw <- fread(file.path(output, sprintf("%s_%dkb_observed.tsv.gz", tp, width)))
    former <- vc[age == tp & resolution == width * 1000L]
    match_rows <- match(raw$old_id, former$old_id)
    stopifnot(!anyNA(match_rows), !anyDuplicated(match_rows), all(former$passed[match_rows]),
              all(former$start1[match_rows] == raw$start1), all(former$start2[match_rows] == raw$start2))
    a <- as.matrix(former[match_rows, ..central])
    b <- as.matrix(raw[, ..samples])
    correlations <- cor(within_group(a), within_group(b))
    d <- data.table(age = tp, kb = width, n = nrow(a),
                    old = rep(samples, times = 6), new = rep(samples, each = 6), r = as.vector(correlations))
    d[, same := old == new]
    d
}
p13_wide <- compare_libraries("P13", 25L)
print(p13_wide[same == TRUE])
# 30c.5  Compare all sample pairs, including unlike labels -------------------
library_pairs <- list()
for (tp in c("adult", "P13")) for (kb in c(5L, 10L, 25L)) {
    library_pairs[[paste(tp, kb)]] <- if (tp == "P13" && kb == 25L) p13_wide else compare_libraries(tp, kb)
}
identity <- rbindlist(library_pairs)
print(identity[, .(lowest = min(r), highest = max(r)), by = same])
fwrite(identity, file.path(output, "identity.tsv"), sep = "\t")
identity_plot <- ggplot(identity, aes(new, old, fill = r)) +
    geom_tile(colour = "white") +
    scale_fill_gradient2(low = "#9f3739", mid = "white", high = "#286680", limits = c(-1, 1)) +
    scale_y_discrete(limits = rev(samples)) +
    facet_grid(age ~ kb, labeller = labeller(kb = function(x) paste(x, "kb"))) +
    coord_equal() + theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()) +
    labs(x = "Raw library", y = "VC library", fill = "Pearson r",
         title = "Within-genotype residuals of log(1 + contact count)",
         subtitle = "The P13 chr8 control repeats the same VC normalization to check library labels.")
ggsave(figure, identity_plot, width = 9.5, height = 6.6)
cat("Saved correlations and", figure, "\n")
