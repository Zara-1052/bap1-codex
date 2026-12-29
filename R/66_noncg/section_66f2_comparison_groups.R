# 66_noncg/section_66f2_comparison_groups.R
# Which intervals distinguish a signal around genes from one around peaks?
# Unit  a zero-based interval ID within one named comparison group
# Inputs  66e1 overlap and eligibility fields, 66f1 gene panel
# Outputs  66_noncg/tables/{pilot_groups.rds,pilot_group_sizes.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66f2_comparison_groups.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("31_panels/overlap_measures.R")
setDTthreads(1L)
out <- "66_noncg/tables"
regions <- readRDS(file.path(out, "pilot_regions.rds"))
profiles <- readRDS(file.path(out, "pilot_gene_profiles.rds"))
gene <- profiles$genes
fields <- c("CA_d_raw","CA_edger_logFC","CA_d_quantile","excess_d_raw","CH_edger_logFC")

# 66f2.1  Assign deciles within each eligible gene population --------------
# No pilot value enters these ranks. The quantile function removes tied
# boundaries and returns a right-closed class, including the lower endpoint.
group_records <- function(feature_name, name, labels, rows) {
    parts <- split(rows, as.character(labels))
    data.table(feature = feature_name, subset = name, group = names(parts),
               n_interval = lengths(parts), indices = unname(parts))
}
gene_groups <- list()
for (label in names(profiles$groups)) {
    d <- gene[profiles$groups[[label]]]
    for (field in fields) {
        decile <- width_decile(d[[field]])
        stopifnot(!anyNA(decile), uniqueN(decile) == 10L)
        name <- paste(label,field,sep = "_")
        gene_groups[[name]] <- group_records("gene", name, decile, d$row)
    }
    for (context in c("CH","CA")) {
        sig <- d[[paste0(context,"_edger_fdr")]] < .05
        beta <- d[[paste0(context,"_edger_logFC")]]
        status <- fcase(!sig,"invariant", beta > 0,"up", beta < 0,"down", default = NA_character_)
        stopifnot(!anyNA(status))
        name <- paste(label,context,"edge_sig",sep = "_")
        gene_groups[[name]] <- group_records("gene", name, status, d$row)
    }
}
print(gene_groups$long_CA_d_raw[, .(feature, subset, group, n_interval)])

# 66f2.2  Preserve the broader and narrower peak cohorts independently -----
# All peaks exclude the Cre mask. The stricter 'clean' group excludes
# same-feature overlaps, both extended masks and chromosome edges.
peaks <- regions[feature != "gene" & !cre]
peak_groups <- list()
for (mark in unique(peaks$feature)) {
    x <- peaks[feature == mark]
    sets <- list(all = rep(TRUE,nrow(x)), genic = x$n_gene >= 1L, outside = x$n_gene == 0L,
                 clean = !x$black_100k & !x$cre_100k & !x$near_edge & x$n_same == 0L)
    if (mark %in% c("K119ub","GST401","GSTbroad")) {
        sets$small <- x$width < 1000L
        sets$medium <- x$width >= 1000L & x$width < 3000L
        sets$large <- x$width >= 3000L
    }
    if (mark %in% c("GST401","GSTbroad")) {
        sets$gainUb <- x$ub_up > 0L
        sets$lossUb <- x$ub_down > 0L
        sets$noUb <- x$ub_up + x$ub_down + x$ub_invariant == 0L
    }
    if (mark == "K119ub") {
        sets$gainGST <- x$GST401_up > 0L
        sets$lossGST <- x$GST401_down > 0L
        sets$noDiffGST <- x$GST401_up + x$GST401_down == 0L
        sets$lossAc <- x$K27ac_down > 0L
        sets$gainAc <- x$K27ac_up > 0L
        sets$noDiffAc <- x$K27ac_down + x$K27ac_up == 0L
    }
    for (name in names(sets)) {
        rows <- x[sets[[name]]]
        if (!nrow(rows)) next
        peak_groups[[paste(mark,name)]] <- group_records(mark, name, rows$group, rows$row)
    }
}
groups <- rbind(rbindlist(gene_groups), rbindlist(peak_groups))
stopifnot(!anyDuplicated(groups, by = c("feature","subset","group")),
          all(vapply(groups$indices, function(i) !anyDuplicated(i), TRUE)))
print(groups[, .N, by = feature])
saveRDS(groups, file.path(out,"pilot_groups.rds"))
write_precise(groups[, !"indices"], file.path(out,"pilot_group_sizes.tsv"))
cat("Saved", nrow(groups), "comparison groups and their membership in", out, "\n")
