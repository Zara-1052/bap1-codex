# Rscript verification/contacts/check_37v.R
# Verify the source display density, every cell-state point, each split
# and the final reported effects and intervals. The reference density
# is independently reconstructed with the archived plotting engine.
source("verification/contacts/compare.R")
source("shared/decimal_input.R")
out <- "37_nuclear/tables"
prior <- "../investigations/nuclear/results"
ref <- function(name) as.data.table(tsv_decimal(file.path(prior, name)))
checks <- list()
hex <- readRDS(file.path(out, "history_hexagons.rds"))
sites <- ref("normal_lineage_scores.tsv.gz")
checks$sites <- check_columns(hex$assignments, sites, "plotted activation scores", "source_index",
                               fields = c("Zhao", "Frank"), tolerance = 1e-12)
matplotlib <- reticulate::import("matplotlib", convert = FALSE)
matplotlib$use("Agg")
plot <- reticulate::import("matplotlib.pyplot", convert = FALSE)
figure <- plot$figure()
cells <- plot$hexbin(sites$Zhao, sites$Frank, gridsize = reticulate::tuple(65L, 43L), mincnt = 1L)
coordinates <- array_from_file(cells$get_offsets())
counts <- array_from_file(cells$get_array())
plot$close(figure)
prior_cells <- data.table(x = coordinates[, 1], y = coordinates[, 2], count = counts)
ordered <- function(t) t[base::order(t$x, t$y)]
checks$counts <- check_columns(ordered(hex$counts), ordered(prior_cells), "original hexagons",
                              exact = "count", tolerance = 1e-12)
exposure <- ref("history_balances.tsv.gz")
sex <- exposure[model == "raw" & grepl("^P[0-9]+_[FM]_", mark)]
states <- c("P07_prog", "P07_diff", "P07_mature", "P14_diff", "P14_mature", "P63_mature")
sex[, category := sub("_[MF]_", "_", mark)]
sex <- sex[category %in% states]
sex[, x := match(category, states) + ifelse(target == "Frank", -.12, .12) + ifelse(grepl("_F_", mark), -.04, .04)]
checks$sex <- check_columns(fread(file.path(out, "history_access_plot.tsv")), sex, "sex-specific profiles",
                            keys = c("mark", "target"), fields = c("log_ratio", "x"), tolerance = 1e-10)
held <- ref("temporal_split_effects.tsv.gz")
uses <- held[stage == "adult" & model == "study_both" &
             ((mark == "core_sum" & method == "mean") | (mark == "ac" & method == "ratio"))]
uses[, x := 4 + ifelse(target == "Frank", -.15, .15) + seq(-.083, .083, length.out = 4), by = .(target, mark)]
uses[, average := mean(delta), by = .(target, mark)]
checks$held <- check_columns(fread(file.path(out, "history_split_plot.tsv")), uses, "overlapping splits",
                         c("mark", "target", "c", "h"), fields = c("x", "delta", "average"), tolerance = 1e-8, relative = 1e-8)
checks$published <- check_columns(fread(file.path(out, "history_figure.tsv")), ref("history_figure.tsv"),
                  "published figure", c("target", "mark", "model"), exact = c("n_high", "n_low"),
                  tolerance = 1e-8, relative = 1e-8)
write_comparisons(checks, "37v.tsv")
