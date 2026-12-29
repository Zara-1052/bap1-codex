# 36_architecture/section_36d2_partner_components.R
# Does a change in partner density reflect new partners or new distance weights?
# Unit  a near, long cis or trans contribution per region and library
# Inputs  36c1–2 normal changes, lab densities and distance weights
# Outputs  36_architecture/tables/{decomposition.tsv,partner_components.rds}
# Working directory  research/R. Rscript 36_architecture/section_36d2_partner_components.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/reference_changes.R")
source("36_architecture/contrast_statistics.R")
setDTthreads(1L)
out <- "36_architecture/tables"
data <- architecture_data(out)
x <- normal_changes(data$regions)$mature
channels <- c("near","ultra","trans")
baseline <- 8000

# 36d2.1  Separate partner composition, abundance and their product -------
# For each region decompose weight × mean around the twelve-library
# means. Subtracting 8,000 CGs per million from the weight contribution
# shifts its reference level. It cancels when weights sum to one.
decompose <- function(form) {
    parts <- list()
    for (channel in channels) {
        density <- data$lab[[paste(form, channel, sep = "_")]]
        weight <- data$lab[[paste(form, "w", channel, sep = "_")]]
        mean_density <- rowMeans(density)
        mean_weight <- rowMeans(weight)
        parts[[paste0(channel, "_within")]] <- (density - mean_density) * mean_weight
        parts[[paste0(channel, "_weight")]] <- (weight - mean_weight) * (mean_density - baseline)
        parts[[paste0(channel, "_cross")]] <- (density - mean_density) * (weight - mean_weight)
    }
    for (term in c("within","weight","cross")) {
        parts[[term]] <- Reduce(`+`, parts[paste(channels, term, sep = "_")])
    }
    parts$total <- data$lab[[paste0(form, "_all")]]
    # The comparison removes regional and library means. Retain the
    # historical allowance for the eleven-digit intermediate exports.
    remove_means <- function(x) {
        by_sample <- adjust_profile(x)
        by_sample - rowMeans(by_sample)
    }
    sum_terms <- remove_means(parts$within + parts$weight + parts$cross)
    discrepancy <- max(abs(remove_means(parts$total) - sum_terms))
    cat(form, "maximum reconstruction error", discrepancy, "CpGs per million\n")
    stopifnot(discrepancy < 2e-5)
    parts
}

# 36d2.2  Ask which parts track the same normal change ---------------------
forms <- list(balanced = decompose("balanced"), raw = decompose("raw"))
results <- list()
for (form in names(forms)) {
    parts <- forms[[form]]
    for (name in names(parts)) {
        fit <- hic_projection(x, parts[[name]], data$regions$chrom, spatial = TRUE)
        results[[length(results) + 1L]] <- cbind(fit$contrasts, form = form, component = name)
    }
}
projection <- rbindlist(results)
print(projection[contrast == "interaction", .(form, component, estimate, lo, hi)])
saveRDS(list(idx = data$regions$idx, terms = forms), file.path(out, "partner_components.rds"))
write_precise(projection, file.path(out, "decomposition.tsv"))
cat("Saved", nrow(projection), "component contrasts in", out, "\n")
