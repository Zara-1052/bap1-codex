# 39_contact_reviews/section_39m3_spatial_effects.R
# Do interval overlap and covered-base odds give the same direction at loop anchors?
# Unit  a chromatin peak query and a direction-specific set of merged loop anchors
# Inputs  39m1 interval definitions, 39m2 placements for the two loop masks
# Outputs  39_contact_reviews/tables/{spatial_effects.tsv,spatial_supported.tsv,
#          spatial_versions.tsv,spatial_labels.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39m3_spatial_effects.R

source("31_panels/spatial.R")
source("shared/precision.R")
out <- "39_contact_reviews/tables"
data <- readRDS(file.path(out,"spatial_inputs.rds"))
space <- data$footprint
results <- supported <- list()
for (query in names(data$queries)) {
    d <- readRDS(file.path(out,"spatial_draws",paste0(query,".rds")))
    x <- d$query
    within <- overlapsAny(as_ranges(x),as_ranges(space),type = "within")
    stopifnot(nrow(d$draws) == 10000L)
    for (target in names(data$targets)) {
        y <- data$targets[[target]]
        version <- sub("_.*$","",target)
        label <- sub("^[^_]+_","",target)

        # 39m3.1  Compare interval hits with a uniform legal placement ----
        # The lab used a doubled smaller tail and one correction for the
        # finite draws. Keep the plotted rounded values separate.
        observed <- sum(hits(x,y))
        stopifnot(observed == d$observed[[target]])
        null <- d$draws[,target]
        mu <- mean(null)
        sd <- sd(null)
        z <- if (sd > 0) (observed - mu) / sd else 0
        p <- min(1,(2*min(sum(null >= observed), sum(null <= observed)) + 1) / (length(null)+1))
        effect <- if (observed > 0) min(10,max(-10,log2(observed / mu))) else -10
        row <- data.table(version, QuerySet = query, TargetSet = label, n_query = nrow(x), observed,
                          null_mean = mu, null_sd = sd, z, p_perm = p, log2OE_perm = effect)
        results[[length(results)+1L]] <- cbind(row,base_effect(space,x,y))

        # 39m3.2  Assess comparable support without another simulation ----
        # The original observed peaks include intervals extending outside
        # the clean footprint. The random locations are entirely inside.
        # Restrict both sides to widths of fully contained observations
        # and use the exact number of possible starts at each width.
        probability <- legal_probability(space,y,x$end - x$start)
        selected <- sum(hits(x[within],y))
        supported[[length(supported)+1L]] <- data.table(version, QuerySet = query, TargetSet = label,
              n = nrow(x), expected = sum(probability), supported = sum(within), observed = selected,
              expected_supported = sum(probability[within]),
              log2OE_supported = log2(selected / sum(probability[within])))
    }
    cat(query,nrow(x),"query intervals and",sum(within),"within the placement space\n")
}
effects <- rbindlist(results)
effects[, padj := p.adjust(p_perm,"BH"),by = version]
labels <- copy(effects)
labels[, c("null_mean","null_sd","z") := .(round(null_mean,3),round(null_sd,3),round(z,3))]
labels[, log2OE_perm := round(log2OE_perm,4)]
labels[, `:=`(log2OE_from_printed = log2(observed/null_mean),
          opposite_sign = sign(log2OE_perm) != sign(log2OR), sig = padj < .05)]
print(labels[, .(opposite_sign = sum(opposite_sign), calls = sum(sig)),by = version])
compare <- merge(labels[version == "lab"],labels[version == "bed"],by = c("QuerySet","TargetSet"),
                 suffixes = c("_lab","_bed"))
compare[, `:=`(delta = log2OE_perm_bed - log2OE_perm_lab,
               sign_change = sign(log2OE_perm_bed) != sign(log2OE_perm_lab),
               decision_change = sig_bed != sig_lab)]
print(compare[, .(max_change = max(abs(delta)),sign = sum(sign_change),decision = sum(decision_change))])
write_precise(effects,file.path(out,"spatial_effects.tsv"))
write_precise(labels,file.path(out,"spatial_labels.tsv"))
write_precise(rbindlist(supported),file.path(out,"spatial_supported.tsv"))
write_precise(compare,file.path(out,"spatial_versions.tsv"))
cat("Saved",nrow(effects),"spatial comparisons and covered-base odds in",out,"\n")
