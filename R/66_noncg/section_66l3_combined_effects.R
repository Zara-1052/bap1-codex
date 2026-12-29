# 66_noncg/section_66l3_combined_effects.R
# Does a site-mean contrast agree with an equal-interval contrast?
# Unit  an autosomal interval with one or more shared measurements in a context
# Inputs  66l2 combined sums, 66g2 mark features, 66k5 pairs, 66m1 ATAC metadata
# Outputs  66_noncg/tables/combined_contrasts.tsv, combined_groups.rds,
#          historical/combined_{previous,width_effects}.tsv
# Working directory  research/R. Rscript 66_noncg/section_66l3_combined_effects.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/feature_tables.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
past <- "66_noncg/historical"
windows <- readRDS(file.path(out,"combined_intervals.rds"))
atac <- readRDS("66_noncg/spatial/intervals.rds")[assay == "atac"]
pairs <- readRDS(file.path(out,"motif_matched_pairs.rds"))[subset == "main" & emseq_CAother != 0]
contexts <- c("CAC","CA","CC","CAother","CTC")
data_fields <- as.vector(outer(contexts,c("n","ctrl","mut"),paste,sep = "_"))
epsilon <- 1e-6

# 66l3.1  A locus with no shared observations is excluded separately
# for each context. A directional call omits shifts within 1e-6 points.
context_shifts <- function(x,assay,group,subset) {
    results <- list()
    for (name in contexts) {
        value <- function(k) x[[paste(name,k,sep = "_")]]
        keep <- value("n") > 0
        if (!any(keep)) next
        ctrl <- value("ctrl")[keep]
        mut <- value("mut")[keep]
        n <- value("n")[keep]
        changes <- 100*(mut - ctrl) / n
        results[[name]] <- data.table(assay,group,subset,context = name,n_interval = nrow(x),
                 n_observed = sum(keep),n_sites = sum(n),n_increase = sum(changes > epsilon),
                 n_decrease = sum(changes < -epsilon),ctrl = 100*sum(ctrl)/sum(n),mut = 100*sum(mut)/sum(n),
                 delta_site = 100*(sum(mut)-sum(ctrl))/sum(n),delta_locus = mean(changes),median = median(changes))
    }
    rbindlist(results)
}

# 66l3.2  Compare broad peaks and the nominal 401 bp peak set
# Only the second set has the local CG and no-reference-CpG checks.
# Restore the broader early mask separately for the width audit.
tests <- previous <- ids <- list()
for (label in c("GST401","GSTbroad")) {
    feature <- read_features(label,c("row","core_cre","signal_ok","nref","nref_200","cg_mc_log2fc","group"))
    x <- merge(windows[feature == label],feature,by = "row",sort = FALSE)
    stopifnot(nrow(x) == nrow(feature),!anyDuplicated(x$row))
    for (direction in unique(x$group)) {
        d <- x[!core_cre & group == direction]
        groups <- list(noncre = rep(TRUE,nrow(d)))
        if (label == "GST401") {
            no_cpg <- d$signal_ok & d$nref_200 == 0L
            previous[[direction]] <- context_shifts(d[no_cpg],label,direction,"CpGabsent")
            groups$CpGabsent <- no_cpg & (d$end - d$start == 401L)
            groups$sec56_CGnotincr <- d$signal_ok & d$cg_mc_log2fc <= 0
        }
        for (name in names(groups)) {
            use <- which(groups[[name]])
            key <- paste(label,direction,name)
            tests[[key]] <- context_shifts(d[use],label,direction,name)
            ids[[key]] <- d[use,.(chr,row)]
        }
    }
}

# 66l3.3  Compare the center with two pooled flank intervals per ATAC peak
# Sum the two arms first. Neither their length nor their number of sites
# can turn a single ATAC summit into two independent observations.
for (zone in c("core","flank")) {
    names <- if (zone == "core") "core" else c("left","right")
    loci <- windows[feature %in% names,lapply(.SD,sum),by = row,.SDcols = data_fields]
    x <- merge(loci,atac[,.(row = id,direction,isolated)],by = "row",sort = FALSE)
    stopifnot(nrow(x) == nrow(atac),!anyDuplicated(x$row))
    for (direction_label in unique(x$direction)) {
        d <- x[direction == direction_label]
        tests[[paste("ATAC",zone,direction_label)]] <- context_shifts(d,"ATAC",direction_label,zone)
        tests[[paste("isolated",zone,direction_label)]] <- context_shifts(d[isolated == TRUE],
                                              "ATAC_isolated",direction_label,zone)
    }
}

# 66l3.4  Use the exact coordinates of each sequence-matched segment
for (label in c("pair_CAC","pair_CTC")) {
    x <- merge(windows[feature == label],pairs[,.(chr,row,emseq_CAother)],by = c("chr","row"),sort = FALSE)
    stopifnot(nrow(x) == nrow(pairs),!anyDuplicated(x,by = c("chr","row")))
    for (sign in c(-1L,1L)) {
        group <- if (sign > 0L) "high" else "low"
        tests[[paste(label,group)]] <- context_shifts(x[emseq_CAother == sign],label,group,"main")
    }
}
current <- rbindlist(tests)
earlier <- rbind(current[subset != "CpGabsent"],rbindlist(previous))
width <- merge(current[subset == "CpGabsent"],rbindlist(previous),
            by = c("assay","group","subset","context"),suffixes = c("_corrected","_earlier"))
width[, `:=`(site_difference = delta_site_corrected-delta_site_earlier,
          locus_difference = delta_locus_corrected-delta_locus_earlier,
          changed_sign = sign(delta_site_corrected) != sign(delta_site_earlier))]
print(width[,.(group,context,n_interval_earlier,n_interval_corrected,site_difference,locus_difference)])
print(current[context == "CAC" & assay == "ATAC" & group == "loss"])
write_precise(current,file.path(out,"combined_contrasts.tsv"))
write_precise(earlier,file.path(past,"combined_previous.tsv"))
write_precise(width,file.path(past,"combined_width_effects.tsv"))
saveRDS(ids,file.path(out,"combined_groups.rds"))
cat("Saved",nrow(current),"interval comparisons under",out,"\n")
