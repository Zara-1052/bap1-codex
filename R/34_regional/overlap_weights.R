# 34_regional/overlap_weights.R
# Shared sample splits and two-arm overlap weights used before and after
# conditioning on nuclear RNA. All row indices refer to the 34f bin order.
source("34_regional/axis_models.R")
balance_marks <- c("me3","ac","k36me2","k36me3","atac","ring")
balance_name <- function(subject, band) {
    paste0(subject,"_within_",if (subject == "U") "P" else "U", band)
}

# Estimate H2AK119ub control rank in the held-out half. The denominator
# for percentiles is all clean bins, even those with fewer than ten CpGs.
control_profiles <- function(d, out) {
    all <- readRDS(file.path(out,"multi25.rds"))[clean == TRUE]
    tracks <- fread(file.path(out,"multi25_metadata.tsv"))
    controls <- tracks[stage == "adult" & mark == "ub" & condition == "ctrl", track]
    stopifnot(length(controls) == 6L)
    for (half in 0:1) {
        selected <- controls[seq.int(1L + half,length(controls),2L)]
        ranks <- apply(as.matrix(all[, ..selected]),2L,rank) / nrow(all)
        all[, (paste0("adult_ub_ctrlhalf",half)) := replicate_means(ranks) * 100]
    }
    x <- all[ncg >= 10L]
    for (field in c("chrom","start","end")) stopifnot(identical(x[[field]], d[[field]]))
    x
}

# Leave one of three Hi-C indices and one of two alternating histone
# halves aside. The two labels are computational splits, without any
# assumption that identically numbered libraries belong to one animal.
selection_split <- function(d, held_pc, held_u) {
    stopifnot(held_pc %in% 1:3, held_u %in% 1:2)
    pc_columns <- paste0("adult_lib",setdiff(1:3,held_pc) - 1L)
    z <- data.table(U_select = d[[paste0("adult_ub_half",2L - held_u)]],
                    U_check = d[[paste0("adult_ub_half",held_u - 1L)]],
                    P_select = replicate_means(as.matrix(d[, ..pc_columns])),
                    P_check = d[[paste0("adult_lib",held_pc - 1L)]])
    z[, U := quantile_bins(U_select,5L,FALSE)]
    z[, P := quantile_bins(P_select,5L,FALSE)]
    z
}

# Within one extreme fifth of the other exposure, compare fifth 5 to
# fifth 1. Include both selecting and held-out values of the other change.
balance_design <- function(d, raw, split, subject, band, held_pc, held_u, mode, extra = character()) {
    other <- if (subject == "U") "P" else "U"
    rows <- which(split[[subject]] %in% c(1L,5L) & split[[other]] == band)
    high <- split[[subject]][rows] == 5L
    selected <- split[rows, .(U_select,U_check,P_select,P_check)]
    x <- d[rows, ..sequence_fields]
    x[, other_select := selected[[paste0(other,"_select")]]]
    x[, other_check := selected[[paste0(other,"_check")]]]
    if (mode %in% c("baseline","plus_changes")) {
        x[, adult_pc_base := raw[[paste0("adult_ctrl_M",held_pc)]][rows]]
        x[, early_pc_base := d$P13_ctrl[rows]]
        x[, adult_ub_ctrl := raw[[paste0("adult_ub_ctrlhalf",held_u - 1L)]][rows]]
        x[, early_ub_base := d$P12_ub_baseline[rows]]
        for (mark in balance_marks) x[, (mark) := d[[paste0("adult_",mark,"_baseline")]][rows]]
        x[, early_me3 := d$P12_me3_baseline[rows]]
        x[, early_ac := d$P12_ac_baseline[rows]]
    }
    if (mode == "plus_changes") {
        for (mark in balance_marks) x[, (paste0("d",mark)) := d[[paste0("adult_",mark,"_response")]][rows]]
    }
    squared <- c("other_select","other_check","adult_pc_base","early_pc_base","adult_ub_ctrl",
                 "me3","ac","k36me2","k36me3","atac","log_nref","fraction_covered")
    for (field in intersect(squared,names(x))) x[, (paste0(field,"_sq")) := get(field)^2]
    if (mode != "sequence") {
        x[, joint_pc_ub := adult_pc_base * adult_ub_ctrl]
        x[, pc_context := adult_pc_base * other_select]
        x[, active := ac * atac]
        x[, pc_sign := as.numeric(adult_pc_base > 0)]
    }
    if (length(extra)) {
        stopifnot(!any(extra %in% names(x)))
        x <- cbind(x, d[rows, ..extra])
    }
    # Omit the first observed chromosome as the reference indicator.
    ch <- d$chrom[rows]
    chromosomes <- sort(unique(ch), method = "radix")
    for (label in chromosomes[-1L]) x[, (label) := as.numeric(ch == label)]
    stopifnot(!anyDuplicated(names(x)), any(high), any(!high))
    list(rows = rows, high = high, x = as.matrix(x), selected = selected)
}

# Fit the unpenalized logistic probability of the high group by
# iteratively reweighted least squares. The stopping criterion compares
# consecutive deviances on the absolute scale. Rows stay in genomic order.
overlap_logit <- function(design, high) {
    y <- as.numeric(high)
    probability <- (y + .5)/2
    eta <- qlogis(probability)
    deviance <- function(p) -2 * sum(log(ifelse(high,p,1 - p) + 1e-20))
    previous <- deviance(probability)
    for (iteration in 1:150) {
        p <- pmin(1 - .Machine$double.eps,pmax(.Machine$double.eps,probability))
        variance <- p * (1 - p)
        working <- eta + (y - probability) / variance
        w <- sqrt(variance)
        weighted_x <- design * w
        weighted_y <- working * w
        fit <- lm.fit(weighted_x, weighted_y, tol = 1e-13)
        if (fit$rank != ncol(design)) stop("Singular weighted design at iteration ",iteration)
        eta <- as.vector(design %*% fit$coefficients)
        probability <- 1/(1 + exp(-eta))
        change <- abs(deviance(probability) - previous)
        if (change <= 1e-10) break
        previous <- deviance(probability)
    }
    if (change > 1e-10) stop("No deviance convergence at 150 iterations")
    # As in the original GLM, use a pseudoinverse in the final weighted fit.
    decomposition <- svd(weighted_x)
    keep <- decomposition$d > max(decomposition$d) * 1e-15
    coefficients <- decomposition$v[,keep,drop = FALSE] %*%
        (crossprod(decomposition$u[,keep,drop = FALSE],weighted_y) / decomposition$d[keep])
    eta <- as.vector(design %*% coefficients)
    list(eta = eta, probability = 1/(1 + exp(-eta)), beta = as.vector(coefficients),
         iterations = iteration, deviance_change = change)
}

# The two arms receive equal total mass. A bin contributes most when
# its observed covariates also make the opposite assignment plausible.
overlap_fit <- function(x, high) {
    stopifnot(all(is.finite(x)))
    center <- colMeans(x)
    centered <- sweep(x, 2L, center)
    spread <- sqrt(colMeans(centered^2))
    spread[spread == 0] <- 1
    z <- sweep(centered, 2L, spread, "/")
    pivot <- qr(z, LAPACK = TRUE)
    rank <- sum(abs(diag(qr.R(pivot))) > 1e-8)
    keep <- pivot$pivot[seq_len(rank)]
    design <- cbind(intercept = 1, z[,keep,drop = FALSE])
    fit <- overlap_logit(design,high)
    a <- ifelse(high, 1 - fit$probability, 0)
    b <- ifelse(high, 0, fit$probability)
    # A large fitted logit can round its probability to exactly one.
    # Also calculate the small tail directly to quantify the lost mass.
    tail <- ifelse(high, plogis(-fit$eta), 0)
    a <- a/sum(a)
    b <- b/sum(b)
    tail <- tail/sum(tail)
    before <- colMeans(z[high, ,drop = FALSE]) - colMeans(z[!high, ,drop = FALSE])
    after <- as.vector(crossprod(a - b,z))
    if (max(abs(after)) >= 1e-6) {
        print(data.table(feature = colnames(x),after)[which.max(abs(after))])
        stop("Mean imbalance exceeds 1e-6 standardized units")
    }
    checks <- data.table(feature = colnames(x), before, after, center, spread,
                         order_in_fit = match(seq_len(ncol(x)),keep))
    list(high = a, low = b, tail = tail, fitted = fit, checks = checks,
         coefficients = setNames(fit$beta,colnames(design)))
}

# Return sparse per-split records. When combining splits, zeros are
# restored outside the selected arms. A region may switch arms across splits.
fit_split <- function(d, raw, split, subject, band, pc, u, mode, extra = character()) {
    inputs <- balance_design(d,raw,split,subject,band,pc,u,mode,extra)
    fit <- overlap_fit(inputs$x, inputs$high)
    weight <- data.table(row = inputs$rows, assigned_high = inputs$high,
        high = fit$high, low = fit$low, high_tail = fit$tail, logit = fit$fitted$eta)
    list(weights = weight, checks = fit$checks, beta = fit$coefficients,
         iterations = fit$fitted$iterations, deviance_change = fit$fitted$deviance_change,
         selected = inputs$selected)
}

average_weights <- function(fits, n) {
    stopifnot(length(fits) == 6L)
    result <- matrix(0,n,3L,dimnames = list(NULL,c("high","low","high_tail")))
    for (fit in fits) {
        w <- fit$weights
        result[w$row, ] <- result[w$row, ] + as.matrix(w[, .(high,low,high_tail)])
    }
    result <- result / length(fits)
    stopifnot(all(result >= 0), all(abs(colSums(result) - 1) < 1e-10))
    result
}
