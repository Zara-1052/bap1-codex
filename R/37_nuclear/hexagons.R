# 37_nuclear/hexagons.R
# Recover the two staggered sets of hexagon centers used to display the
# normal-history density. Counts are assigned before log color scaling.
history_hexagons <- function(sites, nx = 65L, ny = 43L) {
    x <- sites$Zhao
    y <- sites$Frank
    xmin <- min(x) - 1e-9 * diff(range(x))
    xmax <- max(x) + 1e-9 * diff(range(x))
    ymin <- min(y)
    dx <- (xmax - xmin) / nx
    dy <- diff(range(y)) / ny
    u <- (x - xmin) / dx
    v <- (y - ymin) / dy
    # Choose the nearer of two possible centers on a triangular lattice.
    corner <- (u - round(u))^2 + 3 * (v - round(v))^2
    middle <- (u - floor(u) - .5)^2 + 3 * (v - floor(v) - .5)^2
    first <- corner < middle
    cx <- ifelse(first, round(u), floor(u) + .5)
    cy <- ifelse(first, round(v), floor(v) + .5)
    assignments <- data.table(source_index = sites$source_index, Zhao = x, Frank = y,
                              center_x = xmin + cx * dx, center_y = ymin + cy * dy)
    assignments[, cell := .GRP, by = .(center_x, center_y)]
    counts <- assignments[, .(x = center_x[1L], y = center_y[1L], count = .N), by = cell]
    vertices <- counts[, .(x = x + dx * c(.5, .5, 0, -.5, -.5, 0),
                            y = y + dy / 3 * c(-.5, .5, 1, .5, -.5, -1)), by = .(cell, count)]
    stopifnot(sum(counts$count) == nrow(sites), nrow(vertices) == nrow(counts) * 6L)
    list(assignments = assignments, counts = counts, vertices = vertices)
}
