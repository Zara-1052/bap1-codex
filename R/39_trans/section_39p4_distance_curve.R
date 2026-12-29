# 39_trans/section_39p4_distance_curve.R
# Which cis interactions alter the global ranks of trans candidates?
# Unit  an exact genomic separation and its fitted contact probability
# Inputs  39p3 pixel counts, full and thinned endpoint coverage for each map
# Outputs  39_trans/tables/{cis_groups.tsv,curve_lookup.tsv.gz,possible_pairs.tsv,
#          chromosome_pairs.tsv,fit_curves.rds}
# Working directory  research/R. Rscript 39_trans/section_39p4_distance_curve.R

source("39_trans/maps.R")
source("39_trans/distance_model.R")
folder <- file.path(out,"prepared")
ids <- samples$id
versions <- c("raw","matched")

# 39p4.1  See the selection of the first 100 distance groups --------------
example <- readRDS(file.path(folder,"adult_ctrl.rds"))
observed <- example$distances[version == "matched"]
groups <- equal_occupancy(observed)
print(head(groups$groups,10L))
print(tail(groups$groups,3L))

# 39p4.2  Keep all versions of the number of possible cis pairs ----------
# The installed 2.0.8 resolution branch adds n minus lag twice to the
# number of possible cis tests. The first comparison removes only that
# duplication. The second counts actual available pairs once and refits
# the contact curve. Both retain observed trans pairs as the trans family.
results <- summaries <- regions <- curves <- list()
for (name in ids) {
    d <- readRDS(file.path(folder,paste0(name,".rds")))
    for (version_name in versions) {
        matched <- version_name == "matched"
        key <- paste(name,version_name,sep = "_")
        bins <- if (matched) d$bins[kept == TRUE & matched_coverage > 0] else
                             d$bins[autosome == TRUE & full_coverage > 0]
        observed <- d$distances[version == version_name]
        groups <- equal_occupancy(observed)
        original <- installed_grid(bins,groups$groups)
        direct <- enumerated_grid(bins,groups$groups)
        counts <- original$counts
        counts[, `:=`(id = name,version = version_name)]
        regions[[key]] <- counts
        inter <- if (matched) d$summary$inter_pairs else d$summary$raw_trans
        possible <- counts[,.(id = name,version = version_name,loci = sum(positive),
                       reported = sum(reported), no_duplicate = sum(from_grid), unordered = sum(unordered),
                       negative_terms = sum(negative_terms),negative_mass = sum(negative_mass))]
        possible[, `:=`(inter = inter,tests = inter + reported,once = inter + no_duplicate,
                        enumerated = inter + unordered)]
        stopifnot(possible$unordered == sum(direct$possible),possible$reported == 2*sum(original$curve$possible))
        summaries[[key]] <- possible

        # 39p4.3  Compare full precision with the review's rounded refit --
        # FitHiC writes distance as an integer and probability with three
        # significant digits. The independent review approximated the curve
        # using this display and fixed 100 kb start separations.
        total <- sum(observed$contacts)
        table <- original$curve
        table[, probability := (reads / possible) / total]
        table[, `:=`(printed_center = as.integer(center),
                    printed_probability = as.numeric(sprintf("%.2e",probability)),
                    direct_pairs = direct$possible, direct_center = direct$center,
                    direct_probability = (direct$reads / direct$possible) / total)]
        table[, `:=`(id = name,version = version_name)]
        results[[key]] <- table
        curves[[key]] <- list(assigned = groups$lookup,
                  source = distance_spline(table$center,table$probability,observed$distance),
                  enumerated = distance_spline(direct$center,table$direct_probability,observed$distance),
                  rounded = distance_spline(table$printed_center,table$printed_probability,
                                            (observed$distance %/% 100000L) * 100000L))
        print(possible)
    }
}
export <- rbindlist(lapply(curves,function(x) {
    rbindlist(x[c("source","enumerated","rounded")],idcol = "curve")
}),idcol = "model")
write_precise(rbindlist(results),file.path(out,"cis_groups.tsv"))
write_precise(rbindlist(summaries),file.path(out,"possible_pairs.tsv"))
write_precise(rbindlist(regions),file.path(out,"chromosome_pairs.tsv"))
write_precise(export,file.path(out,"curve_lookup.tsv.gz"))
saveRDS(curves,file.path(out,"fit_curves.rds"))
cat("Saved",length(curves),"sets of distance fits in",out,"\n")
