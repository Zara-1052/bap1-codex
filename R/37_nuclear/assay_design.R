# 37_nuclear/assay_design.R
# Build the library order once for protein, accessibility and DNA tests.
source("shared/age_effects.R")

nuclear_tracks <- function() {
    x <- primary_tracks()
    bams <- data.table::fread("20_fragments/tables/local_bams.tsv")
    runs <- data.table::fread("20_fragments/tables/public_metadata.tsv",
                              colClasses = c(collection_date = "character"))
    index <- match(x$track, bams$track)
    paired <- !is.na(index)
    stopifnot(all(x$mark[paired] %in% c("z", "zac", "zub")), all(x$stage[paired] == "adult"))
    x$batch[paired] <- bams$flowcell_lane[index[paired]]
    atac <- x$stage == "adult" & x$mark == "atac"
    id <- paste0("ATAC", x$condition[atac], x$replicate[atac])
    x$batch[atac] <- runs$collection_date[match(id, runs$public_name)]
    stopifnot(!anyNA(x$batch), !anyDuplicated(x$track), all(nzchar(x$batch)))
    x
}

# One library vector, possibly a contrast between two site sets. Age
# effects are computed on biological replicates, without pooling the sites
# into an apparent sample size. See chapter 20 for balanced allocations.
chromatin_test <- function(x, tracks) {
    stopifnot(identical(names(x), tracks$track))
    values <- matrix(x, ncol = 1L, dimnames = list(names(x), NULL))
    as.data.table(track_effects(values, tracks))
}
dna_test <- function(x, pools, by_batch = TRUE) {
    stopifnot(identical(names(x), pools$sample_id))
    values <- matrix(x, ncol = 1L, dimnames = list(names(x), NULL))
    result <- as.data.table(pool_effects(values, pools))
    if (by_batch) {
        adult <- pools$stage == "adult"
        ctrl <- which(adult & pools$condition == "control")
        mut <- which(adult & pools$condition == "mutant")
        stopifnot(identical(pools$sex[mut], pools$sex[ctrl]), identical(pools$batch[mut], pools$batch[ctrl]))
        paired_changes <- x[mut] - x[ctrl]
        result[age == "adult", c("B1", "B2") := list(mean(paired_changes[c(1, 3)]), mean(paired_changes[c(2, 4)]))]
    }
    result
}
# Restore the 10-significant-digit precision used at the text handoff
# without altering upstream RDS data. The later per-site summaries and
# matched histories used this boundary at different points.
printed_table <- function(x, digits = 10L) {
    y <- as.data.table(copy(x))
    cols <- names(y)[vapply(y, is.double, TRUE)]
    for (name in cols) {
        value <- y[[name]]
        changed <- !is.na(value)
        value[changed] <- as.numeric(sprintf(paste0("%.", digits, "g"), value[changed]))
        set(y, j = name, value = value)
    }
    y
}
