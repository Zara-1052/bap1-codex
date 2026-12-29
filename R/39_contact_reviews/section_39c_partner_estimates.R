# 39_contact_reviews/section_39c_partner_estimates.R
# Can direct centered covariances recover the proposed contact preference?
# Unit  a focal gene containing one or more eligible contact comparisons
# Inputs  38 contact measurements, 39a minimum adult effective depth
# Outputs  tables/recovered.tsv.gz, margin_ties.tsv.gz and partner_choices.rds
# Working directory  research/R. Rscript 39_contact_reviews/section_39c_partner_estimates.R

source("39_contact_reviews/partner_data.R")
out <- review_dir
assays <- c("ice_area", "raw_area", "ice_one", "raw_one")
ages <- c("P13", "adult")
cutoffs <- c(1, 1.5, 2)
estimates <- selected <- ties <- list()

# 39c.1  Recover the primary and alternative selection criteria --------------
# The first audit used x > ratio * y. Chapter 38 used a normalized
# difference. Both are evaluated explicitly at the actual displayed cutoff.
for (panel in c("peak", "grid")) {
    study <- partner_population(panel)
    d <- study$rows
    y <- study$values
    for (method in assays) for (age in ages) {
        sides <- partner_scores(d, method, age)
        other_age <- partner_scores(d, method, if (age == "P13") "adult" else "P13")
        masks <- list()
        for (i in 1:2) {
            arm <- names(sides)[i]
            for (cut in cutoffs) {
                x <- sides[[i]]
                z <- sides[[3L - i]]
                decision <- preference_screen(x, z, cut)
                difference <- which(decision != (x > cut * z))
                if (length(difference)) {
                    key <- paste(panel, method, age, arm, cut)
                    ties[[key]] <- data.table(population = panel, assay = method, selection = age, arm = arm,
                        ratio = cut, row = difference - 1L, first = x[difference], second = z[difference],
                        original = (x > cut * z)[difference], normalized = decision[difference])
                }
                if (method != "ice_area" && cut > 1.5) next
                masks[[paste(arm, cut, sep = "_")]] <- decision
            }
            if (i == 1L && age == "P13") masks$all <- rep(TRUE, nrow(d))
            if (method == "ice_area") {
                first <- paste0(age, "_ctrl_M", 1:3, "_", method, "_", arm)
                second <- paste0(age, "_ctrl_M", 1:3, "_", method, "_", names(sides)[3L - i])
                agreed <- as.matrix(d[, ..first]) > as.matrix(d[, ..second])
                masks[[paste0(arm, "_3of3")]] <- rowSums(agreed) == 3L
                preferred <- x > z
                masks[[paste0(arm, "_repeat")]] <- preferred & other_age[[i]] > other_age[[3L - i]]
                if (panel == "grid") {
                    masks[[paste0(arm, "_long")]] <- preferred & d$steps >= 20L
                    masks[[paste0(arm, "_inside15")]] <- preferred & d$inside15
                }
            }
        }

        # 39c.2  Center all six columns, then compute each covariance --------
        # Keep any failed support decisions in the membership file. Weight
        # each focal gene equally on the subset, reusing neither sample
        # nor DNA batch across a single correlation.
        for (condition in names(masks)) {
            rows <- which(masks[[condition]])
            gene <- d$focal[rows]
            chromosome <- d$chrom_id[rows]
            key <- paste(panel, method, age, condition)
            selected[[key]] <- rows
            if (uniqueN(gene) < 40L || uniqueN(chromosome) < 10L) next
            w <- review_weight(gene)
            marks <- if (method == "ice_area") c("F", "T", "H", "M") else c("F", "T")
            for (mark in marks) {
                one <- partner_statistics(cross_triplet(y, rows, 1L, mark), w)
                two <- partner_statistics(cross_triplet(y, rows, 2L, mark), w)
                results <- rbind(one, two, (one + two) / 2)
                meta <- data.table(population = panel, assay = method,
                    selection = if (condition == "all") "all" else age,
                    condition = condition, target = mark, split = c("1_2", "2_1", "mean"),
                    rows = length(w), genes = uniqueN(gene))
                estimates[[paste(key, mark)]] <- cbind(meta, as.data.table(results))
            }
        }
        cat(panel, method, age, "tested", length(masks), "masks\n")
    }
}
effects <- rbindlist(estimates)
stopifnot(!anyDuplicated(effects, by = c("population", "assay", "selection", "condition", "target", "split")))
print(effects[selection == "P13" & assay == "ice_area" & condition == "other_1.5" &
              split == "mean", .(population, target, rows, genes, rho_gap, closer)])
write_precise(effects, file.path(out, "recovered.tsv.gz"))
write_precise(rbindlist(ties), file.path(out, "margin_ties.tsv.gz"))
saveRDS(selected, file.path(out, "partner_choices.rds"))
cat("Saved", nrow(effects), "recovered estimates in", out, "\n")
