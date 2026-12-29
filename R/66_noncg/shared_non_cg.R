# 66_noncg/shared_non_cg.R
# Exact paired coverage controls for the four pilot mice.
source("66_noncg/pilot_measurements.R")
pair_contexts <- c("CAC","CAA","CAG","CAT","CC","CTC","otherCT")
labels <- context_labels
labels[startsWith(labels, "CC")] <- "CC"
labels[startsWith(labels, "CT") & labels != "CTC"] <- "otherCT"
pair_code <- match(labels, pair_contexts)
comparison <- t(combn(1:4,2))
pair_names <- c(apply(comparison - 1L, 1L, paste, collapse = ""), "all")
between_groups <- which(comparison[,1] <= 2L & comparison[,2] >= 3L)
stopifnot(identical(between_groups, 2:5))
paired_path <- function(ch) file.path("66_noncg/paired", paste0(ch, ".h5"))

# Match the two sorted position vectors one to one. The lower-coverage
# library queries the larger. Return both vectors in chromosome order.
common_positions <- function(a, b) {
    if (length(a) > length(b)) {
        swap <- common_positions(b, a)
        return(list(i = swap$j, j = swap$i))
    }
    j <- findInterval(a, b)
    i <- which(j > 0L & a == b[pmax.int(1L, j)])
    list(i = i, j = j[i])
}
# A positive difference means more protection in the second mouse. Sum
# by fixed cutpoints with NA codes excluded from every reported category.
pair_totals <- function(p, type, difference, cuts, first, last) {
    n <- length(cuts) - 1L
    bins <- findInterval(p, cuts)
    stopifnot(all(bins >= 1L & bins <= n))
    slot <- bins + n * (type - 1L)
    cells <- matrix(tabulate(slot, n * length(pair_contexts)), nrow = n)
    observed <- which(!is.na(slot) & difference != 0)
    total <- matrix(0, n, length(pair_contexts))
    if (length(observed)) {
        sums <- rowsum(difference[observed], slot[observed], reorder = FALSE)
        total[as.integer(rownames(sums))] <- sums[,1]
    }
    np <- reticulate::import("numpy", convert = FALSE)
    preceding <- rbind(0L, apply(cells, 2L, cumsum))
    accumulated <- rbind(0, array_from_file(np$cumsum(np$array(total), axis = 0L, dtype = "float64")))
    count <- preceding[last, ] - preceding[first, ]
    effect <- accumulated[last, ] - accumulated[first, ]
    stopifnot(all(count >= 0L), all(abs(effect) <= count + 1e-7))
    list(n = count, d = effect)
}
# Probe short subranges by a separate direct match. A chromosome corner
# outside both files simply gives a count of zero in each class.
direct_pair <- function(a, b, left, right) {
    slice <- function(p) {
        i <- findInterval(c(left,right), p, left.open = TRUE)
        if (i[1] == i[2]) return(integer())
        (i[1] + 1L):i[2]
    }
    i <- slice(a$p)
    j <- slice(b$p)
    id <- match(b$p[j], a$p[i])
    selected <- which(!is.na(id) & !is.na(b$c[j]))
    x <- i[id[selected]]
    y <- j[selected]
    stopifnot(all(a$c[x] == b$c[y]))
    delta <- b$v[y] - a$v[x]
    list(n = tabulate(a$c[x], length(pair_contexts)),
         d = vapply(seq_along(pair_contexts), function(k) sum(delta[a$c[x] == k]), 0))
}
# Read paired arrays in the same increasing zero-based row order as 66e1.
read_paired <- function(rows, method) {
    stopifnot(!is.unsorted(rows, strictly = TRUE), all(rows >= 0L))
    h5 <- reticulate::import("h5py", convert = FALSE)
    axes <- list(NULL,pair_names,pair_contexts)
    n <- d <- array(0, c(length(rows),length(pair_names),length(pair_contexts)), dimnames = axes)
    filled <- logical(length(rows))
    for (ch in paste0("chr", 1:19)) {
        f <- h5$File(paired_path(ch), "r")
        stopifnot(all(unlist(reticulate::py_to_r(f$attrs[["contexts"]])) == pair_contexts),
                  all(unlist(reticulate::py_to_r(f$attrs[["comparisons"]])) == pair_names))
        index <- match(read_region_matrix(f,"row"), rows)
        use <- which(!is.na(index))
        stopifnot(!any(filled[index[use]]))
        n[index[use], , ] <- read_region_matrix(f, paste0(method,"/n"))[use, , , drop = FALSE]
        d[index[use], , ] <- read_region_matrix(f, paste0(method,"/d"))[use, , , drop = FALSE]
        f$close()
        filled[index[use]] <- TRUE
    }
    stopifnot(all(filled))
    list(n = n, d = d)
}
