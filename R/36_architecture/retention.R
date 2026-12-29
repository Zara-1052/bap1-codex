# 36_architecture/retention.R
# Compare the size of development in mutant and control. Under an
# independent-groups model the two age estimates have separate variance
# contributions. Invert a scaled t test to obtain Fieller's bounds.
development_ratio <- function(y) {
    groups <- split(y, rep(1:4, each = length(y)/4))
    means <- vapply(groups, mean, 0)
    variance <- vapply(groups, var, 0) / lengths(groups)
    control <- four_groups["controlAge", ]
    mutant <- four_groups["mutAge", ]
    a <- sum(control * means)
    b <- sum(mutant * means)
    va <- sum(control^2 * variance)
    vb <- sum(mutant^2 * variance)
    # Two prespecified readouts use 97.5% intervals to retain a
    # conservative 95% comparison without pairing different assays.
    t <- qt(1 - .025 / 2, min(lengths(groups)) - 1L)
    A <- a^2 - t^2 * va
    disc <- a^2 * b^2 - A * (b^2 - t^2 * vb)
    bounds <- if (A > 0 && disc > 0) (a*b + c(-1,1) * sqrt(disc)) / A else c(NA_real_, NA_real_)
    data.table(age_c = a, age_m = b, ratio = b / a, lib_lo = bounds[1], lib_hi = bounds[2])
}

# Preserve the number of mutant libraries inside each sex and batch
# stratum. Group indices are defined within age, controls first.
label_choices <- function(stratum) {
    n <- length(stratum)
    mutant <- seq_len(n) > n / 2
    choices <- lapply(split(seq_len(n), stratum), function(i) {
        combn(i, sum(mutant[i]), simplify = FALSE)
    })
    products <- expand.grid(lapply(rev(choices), seq_along))
    matrix <- matrix(FALSE, nrow(products), n)
    for (i in seq_len(nrow(products))) {
        columns <- rev(as.integer(products[i, ]))
        selected <- unlist(Map(function(values, j) values[[j]], choices, columns), use.names = FALSE)
        matrix[i, selected] <- TRUE
    }
    stopifnot(all(rowSums(matrix) == n / 2), any(apply(matrix, 1L, function(row) identical(row, mutant))))
    matrix
}

# Under the sharp null of no genotype effect at either age, every
# admissible assignment contributes one mutant minus control estimate.
# This test has little resolution with three or four libraries per group.
assignment_test <- function(values, early, late) {
    n <- length(values) / 2L
    assigned <- function(x, choices) as.vector((2 * (choices %*% x) - sum(x)) / (length(x)/2))
    a <- assigned(values[seq_len(n)], early)
    b <- assigned(values[n + seq_len(n)], late)
    null <- list(P13 = a, adult = b, interaction = as.vector(outer(b, a, "-")))
    observed <- vapply(split(values, rep(1:4, each = n/2)), mean, 0)
    rbindlist(lapply(names(null), function(k) {
        count <- length(null[[k]])
        observed_delta <- sum(four_groups[k, ] * observed)
        extreme <- sum(abs(null[[k]]) >= abs(observed_delta) - 1e-9)
        data.table(contrast = early_label(k), assignments = count, absolute_ge = extreme,
                   fraction = extreme / count)
    }))
}
