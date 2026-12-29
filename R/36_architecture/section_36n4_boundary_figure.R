# 36_architecture/section_36n4_boundary_figure.R
# Why can an internally consistent count table give a misleading spatial association?
# Unit  one S6 locus or one lab-insulation correlation per width
# Inputs  36j1 Pearson reconstruction, 36j3 historical and inferred projections
# Outputs  36_architecture/figures/boundary_check.pdf and tables/boundary_plot_*
# Working directory  research/R. Rscript 36_architecture/section_36n4_boundary_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
source("36_architecture/measurement_tables.R")
setDTthreads(1L)
out <- "36_architecture/tables"
figures <- "36_architecture/figures"
dir.create(figures, showWarnings = FALSE)
audit <- after_export(fread(file.path(out, "boundary_audit.tsv.gz")))
before <- after_export(fread(file.path(out, "boundary_effects.tsv")))
after <- after_export(fread(file.path(out,"recovered_effects.tsv")))
nx <- 46L
ny <- as.integer(nx / sqrt(3))

# 36n4.1  Bin the printed and recalculated statistics on log axes ----------
# Select the nearer of the two staggered lattice centers. The vertical
# distance is scaled to match a regular hexagon. Keep the source row
# and chosen cell so the count of any shaded hexagon can be checked.
x <- log10(audit[["chi-squared"]])
y <- log10(audit$recomputed)
left <- min(x) - 1e-9 * diff(range(x))
right <- max(x) + 1e-9 * diff(range(x))
bottom <- min(y)
dx <- (right-left) / nx
dy <- diff(range(y)) / ny
u <- (x - left) / dx
v <- (y - bottom) / dy
corner <- (u - round(u))^2 + 3 * (v - round(v))^2
middle <- (u - floor(u) - .5)^2 + 3 * (v - floor(v) - .5)^2
cx <- ifelse(corner < middle, round(u), floor(u) + .5)
cy <- ifelse(corner < middle, round(v), floor(v) + .5)
members <- data.table(excel_row = seq_along(x) + 1L, printed = x, recomputed = y,
                      center_x = left + dx * cx, center_y = bottom + dy * cy)
members[, cell := .GRP, by = .(center_x,center_y)]
counts <- members[, .(x = center_x[1L], y = center_y[1L], n = .N), by = cell]
hexagons <- counts[, .(x = x + dx * c(.5,.5,0,-.5,-.5,0),
                        y = y + dy / 3 * c(-.5,.5,1,.5,-.5,-1)), by = .(cell,n)]
stopifnot(sum(counts$n) == nrow(audit))
print(counts[which.max(n)])

# 36n4.2  Inspect sorted values without using their order as proof ---------
# The reassignment in 36j1 requires a unique score match, while this
# comparison displays all rows including ambiguous cases.
ordered <- data.table(x = sort(x), y = sort(y))
ticks <- c(50,100,300,1000)
axes <- list(geom_abline(intercept = 0,slope = 1,colour = rust,linetype = "dashed",linewidth = .5),
    scale_x_continuous(breaks = log10(ticks),labels = ticks,limits = log10(c(30,1400))),
    scale_y_continuous(breaks = log10(ticks),labels = ticks,limits = log10(c(30,1400))),
    labs(x = "Printed χ²",y = "Recomputed χ²"),axis_theme)
a <- ggplot(hexagons,aes(x,y,group = cell,fill = n)) + geom_polygon() +
    scale_fill_viridis_c(trans = "log10",guide = "none") + axes +
    labs(title = "A   Printed rows",subtitle = "Brighter hexagons contain more loci.")
b <- ggplot(ordered,aes(x,y)) + geom_point(colour = green,size = .7) + axes +
    labs(title = "B   Sorted values",subtitle = "Both lists use the same units.")

# 36n4.3  Show the consequence for independent control Hi-C ---------------
# Correlate S4−S2 prevalence with adult minus P13 insulation at each
# flank width. No Hi-C value was used to select a matching probability.
before <- before[scheme == "ice" & axis == "mature" & contrast == "controlAge" & cov == "none"]
after <- after[scheme == "ice" & axis == "mature" & contrast == "controlAge" & model == "plain"]
lab <- rbind(before[, .(assignment = "Printed", kb = k * 25L, n, pearson)],
             after[, .(assignment = "Reassigned", kb = k * 25L, n, pearson)])
print(lab)
c_plot <- ggplot(lab,aes(kb,pearson,colour = assignment)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = text_alt) +
    geom_line(linewidth = .8) + geom_point(size = 2.4) +
    scale_colour_manual(values = c(Printed = text_alt, Reassigned = green)) +
    scale_x_continuous(breaks = c(100,200,400)) + axis_theme +
    labs(title = "C   Agreement with lab Hi-C", subtitle = "Control age changes in insulation",
         x = "Crossing window per side (kb)", y = "Pearson correlation")
write_precise(members,file.path(out,"boundary_plot_members.tsv.gz"))
write_precise(hexagons,file.path(out,"boundary_plot_hexagons.tsv.gz"))
write_precise(ordered,file.path(out,"boundary_plot_sorted.tsv.gz"))
write_precise(lab,file.path(out,"boundary_plot_insulation.tsv"))
page <- (a | b | c_plot) + plot_layout(widths = c(1,1,1.15), guides = "collect") +
    plot_annotation(title = "Boundary counts and printed genomic rows disagree",
         subtitle = "Mouse Table S6 from Tan et al. contains 41,028 tests across 15 cell types. The dashed line marks equality.",
         caption = paste("A and B use logarithmic scales. In C, the inferred mapping excludes 14 ambiguous rows before applying the contact mask.",
                  "Agreement compares normal S4−S2 boundary probability with the P13-to-adult change in control insulation.",sep = "\n"),
         theme = page_theme) & theme(legend.position = "bottom")
ggsave(file.path(figures,"boundary_check.pdf"),page,width = 13.1,height = 5.5,device = cairo_pdf,bg = "white")
cat("Saved",file.path(figures,"boundary_check.pdf"),"and all panel data\n")
